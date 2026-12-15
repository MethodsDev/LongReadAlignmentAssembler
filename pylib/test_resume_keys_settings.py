#!/usr/bin/env python3

"""Resume caches must be keyed on what produced them, not on a filename.

Two on-disk reuses were keyed on existence alone:

- the per-(contig, strand) shard checkpoint ``__<prefix>.contigtmp/.../<unit>.ok``
  said only "ok", so a run started where a previous run's temp tree survived
  (--no_cleanup, --debug, a killed run, a killed chunk worker) merged that run's
  shards whatever its settings had been (--config_update, --HiFi, --pasa_mode,
  --gtf, --quant_only);
- ``<bam basename>.mapped_primary.count``, the TPM denominator, was reused for any
  bam with the same basename in the cwd.

The shard checkpoint now holds a settings fingerprint and the count has a bam
identity sidecar; a mismatch or a legacy file means recompute.
"""

import importlib.machinery
import importlib.util
import os
import re
import subprocess
import sys

import pysam

import CpuBudget
from test_cpu_budget_cli import LRAA, RUN_TIMEOUT_S, _write_inputs


def _load_lraa():
    loader = importlib.machinery.SourceFileLoader("lraa_resume_keys_test", LRAA)
    spec = importlib.util.spec_from_loader(loader.name, loader)
    module = importlib.util.module_from_spec(spec)
    loader.exec_module(module)
    return module


lraa = _load_lraa()


# ------------------------------------------------------------- shard fingerprint


def _job(tmp_path, **config):
    fasta, bam, gtf = (
        str(tmp_path / "genome.fa"),
        str(tmp_path / "reads.bam"),
        str(tmp_path / "annot.gtf"),
    )
    cfg = {"min_FSM_reads_novel_isoform": 1, "HiFi": False, "tool_threads": 1}
    cfg.update(config)
    return dict(
        unit_id=0,
        work_unit=CpuBudget.WorkUnit("ctgA", "+", cost=5),
        contig_acc="ctgA",
        contig_strand="+",
        genome_fasta_filename=fasta,
        bam_file_for_sg=bam,
        bam_file_for_quant=bam,
        bam_file_for_priors=None,
        input_gtf=gtf,
        config_overrides=cfg,
        QUANT_ONLY=True,
        TOOL_THREADS=1,
        skip=False,
    )


def test_fingerprint_moves_with_settings_and_not_with_cpu(tmp_path):
    _write_inputs(tmp_path)
    base = lraa._shard_settings_fingerprint(_job(tmp_path))
    assert base == lraa._shard_settings_fingerprint(_job(tmp_path))

    other_cfg = _job(tmp_path, min_FSM_reads_novel_isoform=2)
    assert lraa._shard_settings_fingerprint(other_cfg) != base

    hifi = _job(tmp_path, HiFi=True)
    assert lraa._shard_settings_fingerprint(hifi) != base

    discovery = _job(tmp_path)
    discovery["QUANT_ONLY"] = False
    assert lraa._shard_settings_fingerprint(discovery) != base

    no_gtf = _job(tmp_path)
    no_gtf["input_gtf"] = None
    assert lraa._shard_settings_fingerprint(no_gtf) != base

    # an input replaced in place (same path, new size/mtime)
    replaced = _job(tmp_path)
    os.utime(replaced["bam_file_for_quant"], ns=(1, 1))
    assert lraa._shard_settings_fingerprint(replaced) != base
    _write_inputs(tmp_path)
    base = lraa._shard_settings_fingerprint(_job(tmp_path))

    # cpu sizing is not an input: resuming an OOM-killed run at a smaller budget
    # must still reuse its finished shards
    resized = _job(tmp_path, tool_threads=8, cpu_budget=2, component_workers=3)
    resized["TOOL_THREADS"] = 8
    resized["work_unit"] = CpuBudget.WorkUnit("ctgA", "+", cost=999)
    assert lraa._shard_settings_fingerprint(resized) == base


def test_mismatched_checkpoint_is_discarded(tmp_path):
    ok = tmp_path / "ctgA.+.ok"
    ok.write_text("settings:other\n")
    assert lraa._discard_mismatched_shard_checkpoint(str(ok), "settings:mine")
    assert not ok.exists()


def test_matching_checkpoint_is_kept(tmp_path):
    ok = tmp_path / "ctgA.+.ok"
    ok.write_text("settings:mine\n")
    assert not lraa._discard_mismatched_shard_checkpoint(str(ok), "settings:mine")
    assert ok.exists()


def test_legacy_ok_checkpoint_is_discarded(tmp_path):
    ok = tmp_path / "ctgA.+.ok"
    ok.write_text("ok\n")
    assert lraa._discard_mismatched_shard_checkpoint(str(ok), "settings:mine")
    assert not ok.exists()


# ------------------------------------------------- shard resume, end to end (CLI)


def _cli(tmp_path, *extra, budget=2):
    fasta, bam, gtf = (
        str(tmp_path / "genome.fa"),
        str(tmp_path / "reads.bam"),
        str(tmp_path / "annot.gtf"),
    )
    cmd = [
        sys.executable, LRAA,
        "--genome", fasta, "--bam", bam, "--gtf", gtf, "--quant_only",
        "--output_prefix", "resume_test",
        "--no_chunk", "--no_stream_reads", "--no_cleanup",
        "--cpu_budget", str(budget),
    ] + list(extra)
    proc = subprocess.run(
        cmd, cwd=str(tmp_path), capture_output=True, text=True, timeout=RUN_TIMEOUT_S
    )
    assert proc.returncode == 0, proc.stderr[-4000:]
    return proc.stderr


def _shard_oks(tmp_path):
    root = tmp_path / "__resume_test.LRAA.quant-only.contigtmp"
    return sorted(p for p in root.rglob("*.ok") if "__alignment_cache" not in str(p))


def _resumed(stderr):
    m = re.search(r"Resuming (\d+) completed contig/strand jobs", stderr)
    return int(m.group(1)) if m else 0


def _discarded(stderr):
    m = re.search(r"discarded (\d+) of (\d+) checkpointed shards", stderr)
    return (int(m.group(1)), int(m.group(2))) if m else (0, 0)


def test_cli_resume_is_keyed_on_settings(tmp_path):
    _write_inputs(tmp_path)
    _cli(tmp_path)
    oks = _shard_oks(tmp_path)
    assert oks, "fixture expects shard checkpoints under --no_cleanup"
    n = len(oks)
    assert all(p.read_text().startswith("settings:") for p in oks)

    # same settings, different budget: every shard is reused
    err = _cli(tmp_path, budget=1)
    assert _resumed(err) == n, err[-3000:]
    assert _discarded(err) == (0, 0)

    # different settings: nothing is reused, one summary line says why
    err = _cli(tmp_path, "--config_update", '{"min_FSM_reads_novel_isoform": 3}')
    assert _resumed(err) == 0, err[-3000:]
    assert _discarded(err) == (n, n), err[-3000:]
    assert "was written with different settings" not in err  # per-shard detail is debug

    # a checkpoint from before fingerprints ("ok") is recomputed, not trusted
    for p in _shard_oks(tmp_path):
        p.write_text("ok\n")
    err = _cli(tmp_path, "--config_update", '{"min_FSM_reads_novel_isoform": 3}')
    assert _resumed(err) == 0
    assert _discarded(err) == (n, n)


# ------------------------------------------------------------ read count cache


def _write_bam(path, n_reads):
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "c", "LN": 5000}]}
    with pysam.AlignmentFile(path, "wb", header=header) as ofh:
        for i in range(n_reads):
            aln = pysam.AlignedSegment()
            aln.query_name = "r{}".format(i)
            aln.reference_id = 0
            aln.reference_start = 100 + i
            aln.mapping_quality = 60
            aln.cigarstring = "100M"
            aln.query_sequence = "A" * 100
            aln.query_qualities = pysam.qualitystring_to_array("I" * 100)
            ofh.write(aln)
    pysam.index(path)


def test_read_count_cache_follows_the_bam(tmp_path, monkeypatch):
    work = tmp_path / "work"
    work.mkdir()
    monkeypatch.chdir(work)
    bam = str(tmp_path / "a" / "reads.bam")
    os.makedirs(os.path.dirname(bam))
    _write_bam(bam, 7)
    assert lraa.count_reads_from_bam(bam) == 7
    assert (work / "reads.bam.mapped_primary.count.identity").exists()
    assert lraa.count_reads_from_bam(bam) == 7

    # the same bam regenerated in place
    _write_bam(bam, 11)
    os.utime(bam, ns=(1, 1))
    assert lraa.count_reads_from_bam(bam) == 11

    # a different bam with the same basename
    other = str(tmp_path / "b" / "reads.bam")
    os.makedirs(os.path.dirname(other))
    _write_bam(other, 3)
    assert lraa.count_reads_from_bam(other) == 3
    # the count file itself is still one number
    assert (work / "reads.bam.mapped_primary.count").read_text().strip() == "3"


def test_legacy_read_count_without_identity_is_recounted(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    bam = str(tmp_path / "reads.bam")
    _write_bam(bam, 5)
    (tmp_path / "reads.bam.mapped_primary.count").write_text("999\n")
    assert lraa.count_reads_from_bam(bam) == 5
