#!/usr/bin/env python3

"""``--bam_for_cut_selection`` and the per-input severed-read accounting.

Cut placement READS a bam (blocked positions, spanning-read cost), so two runs over
different reads get different cut coordinates. ``--bam_for_cut_selection`` names an
unthinned SUPERSET the cuts are chosen from instead, which gives every run handed the
same source one geometry. The severed-read check then has to hold PER INPUT: a read the
superset selector named may simply be absent from this run's reads.

Moved here from the retired caller-supplied splice-graph tests, which exercised these
same mechanisms alongside ``--bam_for_sg``.
"""

import json
import subprocess
import sys
from pathlib import Path

import pysam
import pytest

REPO = Path(__file__).resolve().parents[1]
CHUNKED_RUN = REPO / "pylib" / "ChunkedRun.py"
CONTIG = "chr1"
CONTIG_LEN = 10000

sys.path.insert(0, str(REPO / "pylib"))
sys.path.insert(0, str(REPO / "util" / "misc"))

import ChunkedRun  # noqa: E402


def _header():
    return pysam.AlignmentHeader.from_dict(
        {
            "HD": {"VN": "1.6", "SO": "coordinate"},
            "SQ": [{"SN": CONTIG, "LN": CONTIG_LEN}],
        }
    )


def _write_bam(path, reads):
    """``reads`` is (name, 0-based start, aligned length, is_reverse), sorted."""

    header = _header()
    with pysam.AlignmentFile(str(path), "wb", header=header) as fh:
        for name, start, length, reverse in reads:
            aln = pysam.AlignedSegment(header)
            aln.query_name = name
            aln.reference_id = 0
            aln.reference_start = start
            aln.mapping_quality = 60
            aln.cigarstring = "{}M".format(length)
            aln.query_sequence = "A" * length
            aln.query_qualities = pysam.qualitystring_to_array("I" * length)
            aln.is_reverse = reverse
            fh.write(aln)
    pysam.index(str(path))
    return Path(path)


def _reads(prefix, starts, length=100, reverse=False):
    return [
        ("{}{}".format(prefix, i), start, length, reverse)
        for i, start in enumerate(starts)
    ]


@pytest.fixture
def inputs(tmp_path):
    """Reads on both orientations so the in-chunk strand split has work to do."""

    genome = tmp_path / "genome.fa"
    genome.write_text(">{}\n{}\n".format(CONTIG, "A" * CONTIG_LEN))
    pysam.faidx(str(genome))

    gtf = tmp_path / "annot.gtf"
    gtf.write_text(
        "\n".join(
            '{}\ttest\texon\t{}\t{}\t.\t{}\t.\tgene_id "{}"; transcript_id "{}";'.format(
                CONTIG, lend, rend, strand, gene, gene + ".t1"
            )
            for gene, lend, rend, strand in (
                ("gplus", 1001, 1400, "+"),
                ("gminus", 3001, 3400, "-"),
            )
        )
        + "\n"
    )

    forward = _reads("fwd", [1000 + 20 * i for i in range(8)])
    reverse = _reads("rev", [3000 + 20 * i for i in range(8)], reverse=True)
    ordered = sorted(forward + reverse, key=lambda r: r[1])
    reads_bam = _write_bam(tmp_path / "reads.bam", ordered)
    return genome, gtf, reads_bam


def _run_chunked(tmp_path, workdir, genome, gtf, bam, *extra):
    cmd = [
        sys.executable,
        str(CHUNKED_RUN),
        "--bam",
        str(bam),
        "--genome_fa",
        str(genome),
        "--gtf",
        str(gtf),
        "--output_dir",
        str(workdir),
        "--cpu_budget",
        "2",
        "--num_total_reads",
        "16",
        "--no_reuse_source_bam",
    ] + [str(x) for x in extra]
    return subprocess.run(
        cmd, capture_output=True, text=True, cwd=str(tmp_path), timeout=1800
    )


def _ok(result):
    combined = result.stdout + result.stderr
    assert result.returncode == 0, combined[-6000:]
    return combined


def _manifests(workdir):
    paths = sorted(Path(workdir).glob("chunks/*/chunk.partition.json"))
    assert paths, "no chunk manifests under {}".format(workdir)
    return [json.loads(p.read_text()) for p in paths]


def test_the_shared_cut_source_gives_two_different_callers_one_geometry(
    tmp_path, inputs
):
    """Two runs whose --bam differ and whose --bam_for_cut_selection is the same
    must partition identically."""

    genome, gtf, reads_bam = inputs
    # Two callers' own reads: disjoint subsets of the superset they were split from.
    left = _write_bam(
        tmp_path / "left.bam", _reads("fwd", [1000 + 40 * i for i in range(4)])
    )
    right = _write_bam(
        tmp_path / "right.bam",
        _reads("rev", [3000 + 40 * i for i in range(4)], reverse=True),
    )

    geometries = []
    for label, bam in (("left", left), ("right", right)):
        workdir = tmp_path / ("work_" + label)
        _ok(
            _run_chunked(
                tmp_path,
                workdir,
                genome,
                gtf,
                bam,
                "--bam_for_cut_selection",
                reads_bam,
                "--num_total_reads",
                "4",
                # small enough that the 10 kb contig is cut at least once
                "--approx_MB_per_cut",
                "0.003",
                "--approx_MB_per_cut_wiggle_window",
                "0.001",
                "--stop_after_make_chunks",
            )
        )
        geometries.append(
            [
                (m["chrom"], m["partition_lend"], m["partition_rend"], m["offset"])
                for m in _manifests(workdir)
            ]
        )

    assert len(geometries[0]) > 1, geometries
    assert geometries[0] == geometries[1], geometries


def test_cut_selection_reads_the_shared_source_not_the_callers_bam(tmp_path, inputs):
    """Cut positions are a deterministic function of the selector's ARGV, so two
    callers get identical geometry exactly when their selection invocations are
    identical. The sentinel names the source only when one was given, so a default
    run's is unchanged."""

    genome, gtf, reads_bam = inputs
    other = _write_bam(tmp_path / "other.bam", _reads("x", [500, 700, 900]))

    def plan(bam, **overrides):
        args = ChunkedRun.default_args(
            bam=str(bam),
            genome_fa=str(genome),
            gtf=str(gtf),
            output_dir=str(tmp_path / "w"),
            **overrides,
        )
        source = ChunkedRun.cut_sources(args, None, "inputs", None)[0]
        return ChunkedRun.cut_selection_plan(
            args, str(tmp_path / "w"), str(tmp_path / "w" / "cuts"), source, CONTIG
        )

    shared = dict(bam_for_cut_selection=str(reads_bam))
    a = plan(reads_bam, **shared)
    b = plan(other, **shared)
    assert a["cmd"] == b["cmd"]
    assert str(reads_bam) in a["cmd"]
    assert str(other) not in a["cmd"]

    bare_a = plan(reads_bam)
    bare_b = plan(other)
    assert bare_a["cmd"] != bare_b["cmd"]
    assert str(other) in bare_b["cmd"]
    assert ".cutsrc_" not in bare_a["token"]
    assert ".cutsrc_" in a["token"]


def test_cut_selection_source_is_refused_with_strand_first_chunking(tmp_path, inputs):
    genome, gtf, reads_bam = inputs
    result = _run_chunked(
        tmp_path,
        tmp_path / "w",
        genome,
        gtf,
        reads_bam,
        "--chunk_by_strand",
        "--bam_for_cut_selection",
        reads_bam,
    )
    assert result.returncode != 0
    assert "--bam_for_cut_selection is strandless-chunking only" in (
        result.stdout + result.stderr
    )


# -------------------------------------------------- severed accounting per input


def _chunk_record(chrom, lend, rend, dropped=()):
    return {
        "chunk_id": "{}_{}".format(chrom, lend),
        "chrom": chrom,
        "strand": "",
        "strandless": True,
        "manifest": {
            "partition_lend": lend,
            "partition_rend": rend,
            "dropped_read_names": list(dropped),
            "counts": {},
        },
    }


def test_shared_cut_positions_are_the_interior_boundaries():
    """The last base of every segment but the last, which is what a cut IS."""

    chunks = [
        _chunk_record(CONTIG, 1, 4000),
        _chunk_record(CONTIG, 4001, 8000),
        _chunk_record(CONTIG, 8001, 10000),
    ]
    assert ChunkedRun.shared_cut_positions(chunks) == {CONTIG: [4000, 8000]}


def test_per_input_accounting_accepts_a_read_only_the_superset_holds(tmp_path):
    """A read the shared selector named but this run does not hold is fine: the
    selection source is a superset, so "named but not dropped here" is expected."""

    cut_dir = tmp_path / "cuts"
    cut_dir.mkdir()
    (cut_dir / "chr1.strandless.dropped_reads.txt").write_text("somebody_elses_read\n")

    both = [("inside", 1000, 100, False), ("straddle", 3950, 100, False)]
    reads = _write_bam(tmp_path / "acct.reads.bam", both)

    chunks = [
        _chunk_record(CONTIG, 1, 4000, dropped=["straddle"]),
        _chunk_record(CONTIG, 4001, 10000, dropped=["straddle"]),
    ]
    report = ChunkedRun.verify_severed_accounting(
        str(cut_dir),
        chunks,
        inputs=[
            {"label": "reads", "bam": str(reads), "names_key": "dropped_read_names"}
        ],
        max_intron_length=0,
    )

    assert report["shared_cut_selection"] is True
    assert report["named_absent_from_extraction_input"] == 1
    assert report["per_input"]["reads"]["severed_at_shared_cuts"] == 1


def test_per_input_accounting_still_fails_on_a_real_geometry_bug(tmp_path):
    """An extraction that dropped nothing while a read straddles the boundary its
    manifests declare -- what a mis-shifted cut produces -- still fails."""

    cut_dir = tmp_path / "cuts2"
    cut_dir.mkdir()
    (cut_dir / "chr1.strandless.dropped_reads.txt").write_text("")

    both = [("inside", 1000, 100, False), ("straddle", 3950, 100, False)]
    reads = _write_bam(tmp_path / "bug.reads.bam", both)

    chunks = [
        _chunk_record(CONTIG, 1, 4000),
        _chunk_record(CONTIG, 4001, 10000),
    ]
    with pytest.raises(ChunkedRun.PipelineError) as excinfo:
        ChunkedRun.verify_severed_accounting(
            str(cut_dir),
            chunks,
            inputs=[
                {
                    "label": "reads",
                    "bam": str(reads),
                    "names_key": "dropped_read_names",
                }
            ],
            max_intron_length=0,
        )
    message = str(excinfo.value)
    assert "severed-read accounting is inexact for the reads input" in message
    assert "straddle" in message


def test_single_source_accounting_is_untouched(tmp_path):
    """No inputs means the one-source check, fatal direction included."""

    cut_dir = tmp_path / "cuts3"
    cut_dir.mkdir()
    (cut_dir / "chr1.strandless.dropped_reads.txt").write_text("never_dropped\n")

    with pytest.raises(ChunkedRun.PipelineError) as excinfo:
        ChunkedRun.verify_severed_accounting(
            str(cut_dir), [_chunk_record(CONTIG, 1, 10000)]
        )
    assert "cut selection named 1 read(s) as severed" in str(excinfo.value)
