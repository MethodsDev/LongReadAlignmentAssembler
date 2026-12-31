#!/usr/bin/env python3
"""A single-exon model with a polyA site and no called TSS, on either strand.

200 unspliced reads end at one polyA site; most are 5' truncated and their most common start
is 90 bases from the site. The model must span the long reads (SE_model_open_start_from_longest_read),
and the same reads mirrored to the other strand must give the mirrored model: a left end moved
on a one-exon model used to be overwritten when its right end was set."""

import json
import random
import re
import subprocess
import sys
from pathlib import Path

import pysam

LRAA = Path(__file__).resolve().parents[1] / "LRAA"
LENGTH, SITE = 8000, 5000
RC = str.maketrans("ACGT", "TGCA")


def _inputs(tmp_path, strand):
    rng = random.Random(7)
    seq = "".join(rng.choice("ACGT") for _ in range(LENGTH))
    seq = seq[: SITE - 24] + "AATAAA" + seq[SITE - 18 : SITE] + "GTCTGCTGTCTTGTGTCTCC" + seq[SITE + 20 :]
    # read lengths: a pile-up of starts at 90, the rest spread up to 1500
    lengths = [90] * 30 + [rng.randint(150, 1400) for _ in range(140)] + [1500] * 30
    spans = [(SITE - n, SITE) for n in lengths]  # 0-based half-open
    if strand == "-":
        seq = seq.translate(RC)[::-1]
        spans = [(LENGTH - b, LENGTH - a) for a, b in spans]
    fa, bam = tmp_path / "g.fa", tmp_path / "r.bam"
    fa.write_text(">chr1\n" + seq + "\n")
    pysam.faidx(str(fa))
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": LENGTH}]}
    with pysam.AlignmentFile(str(bam), "wb", header=header) as out:
        for i, (a, b) in enumerate(sorted(spans)):
            r = pysam.AlignedSegment(out.header)
            r.query_name, r.query_sequence = f"r{i}", seq[a:b]
            r.flag, r.reference_id, r.reference_start = (16 if strand == "-" else 0), 0, a
            r.mapping_quality, r.cigartuples = 60, [(0, b - a)]
            r.query_qualities = pysam.qualitystring_to_array("I" * (b - a))
            r.set_tag("NM", 0)
            out.write(r)
    pysam.index(str(bam))
    return fa, bam


def _models(tmp_path, strand):
    tmp_path.mkdir()
    fa, bam = _inputs(tmp_path, strand)
    # the cap signature is on, and no read here is capped: no TSS is called
    cfg = {"TSS_cap_signature": "on", "TSS_cap_prepass": False, "TSS_cap_G_baseline": 1}
    (tmp_path / "cfg.json").write_text(json.dumps(cfg))
    cmd = [sys.executable, str(LRAA), "--genome", str(fa), "--bam", str(bam), "--HiFi",
           "--output_prefix", "q", "--no_chunk", "--cpu_budget", "1", "--config_update", "cfg.json"]
    run = subprocess.run(cmd, cwd=tmp_path, capture_output=True, text=True)
    assert run.returncode == 0, run.stderr[-3000:]
    gtf = next(p for p in tmp_path.glob("q*.gtf") if "collapsed" not in p.name)
    found = []
    for line in gtf.read_text().splitlines():
        f = line.split("\t")
        if len(f) > 8 and f[2] == "transcript":
            attrs = dict(re.findall(r'(\w+) "([^"]*)"', f[8]))
            found.append((int(f[3]), int(f[4]), f[6], attrs["TSS"], attrs["PolyA"]))
    return found


def test_truncated_reads_do_not_shrink_the_model_on_either_strand(tmp_path):
    plus, minus = _models(tmp_path / "plus", "+"), _models(tmp_path / "minus", "-")
    assert len(plus) == 1 and len(minus) == 1, (plus, minus)
    lend, rend, strand, TSS, polyA = plus[0]
    assert (strand, TSS, polyA) == ("+", "False", "True")
    assert rend == SITE and rend - lend + 1 == 1500
    assert minus[0] == (LENGTH - rend + 1, LENGTH - lend + 1, "-", TSS, polyA)
