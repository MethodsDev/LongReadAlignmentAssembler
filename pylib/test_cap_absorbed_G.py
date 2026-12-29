#!/usr/bin/env python3

"""The cap G that matches the genome: which read starts carry cap information.

An untemplated G opposite the cap is soft clipped only when the genome does not have a
G there; otherwise the aligner extends the alignment over it, the read's start moves 5'
by one base and the read shows no clipped G. TSS_cap_calibration.cap_call classifies a
read start from its visible G run and the genomic G's at its first aligned bases.
"""

import sys
from collections import defaultdict
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT / "pylib") not in sys.path:
    sys.path.insert(0, str(REPO_ROOT / "pylib"))

import LRAA_Globals
import TSS_cap_calibration as T
from GenomeFeature import TSS
from Splice_graph import Splice_graph


@pytest.fixture
def restore_config():
    keep = dict(LRAA_Globals.config)
    yield
    LRAA_Globals.config.clear()
    LRAA_Globals.config.update(keep)


def test_cap_call_single_cell_baseline_0():
    assert T.cap_call(1, 0, 0) is True  # clipped G: capped
    assert T.cap_call(1, 2, 0) is True  # a visible G proves it whatever the genome
    assert T.cap_call(0, 0, 0) is False  # no G anywhere: uncapped
    assert T.cap_call(0, 1, 0) is None  # first aligned base G: the cap G may be it


def test_cap_call_baseline_1_and_3():
    assert T.cap_call(2, 0, 1) is True
    assert T.cap_call(1, 0, 1) is False
    assert T.cap_call(1, 1, 1) is None  # one G may be aligned: 2 = capped
    assert T.cap_call(0, 1, 1) is False  # even with the G aligned, only 1
    assert T.cap_call(3, 0, 3) is False and T.cap_call(4, 1, 3) is True
    assert T.cap_call(2, 1, 3) is False and T.cap_call(2, 2, 3) is None


def test_MAX_ABSORB_never_proves_uncapped():
    assert T.cap_call(0, T.MAX_ABSORB, 10) is None


def test_genomic_G_run_at_start_both_strands():
    seq = "AAAAGGGTTT"  # 1-based: G at 5,6,7
    assert T.genomic_G_run_at_start(seq, 5, True) == 3
    assert T.genomic_G_run_at_start(seq, 6, True) == 2
    assert T.genomic_G_run_at_start(seq, 4, True) == 0
    rseq = "TTTCCCAAAA"  # - strand reads end at C's: 1-based 4,5,6
    assert T.genomic_G_run_at_start(rseq, 6, False) == 3
    assert T.genomic_G_run_at_start(rseq, 4, False) == 1
    assert T.genomic_G_run_at_start(rseq, 7, False) == 0
    assert T.genomic_G_run_at_start("GGGGGGGG", 1, True) == T.MAX_ABSORB


def _graph(seq, strand="+"):
    Splice_graph._TSS_cap_calibration.clear()
    sg = Splice_graph.__new__(Splice_graph)
    sg._contig_acc = "chr1"
    sg._contig_strand = strand
    sg._contig_seq_str = seq
    sg._contig_seq_len = len(seq)
    return sg


def test_a_TSS_after_a_genomic_G_is_not_called_uncapped(restore_config):
    """Single-cell library (baseline 0). True TSS at 1001 with a genomic G at 1000:
    capped reads align their G to 1000 and start there unclipped (first aligned base G,
    absorb 1); uncapped reads start at 1001 (first base A). Before the fix the capped
    ones counted as uncapped (the base 5' of 1000 is not G) and the uncapped ones were
    dropped, so the site read 0% capped. Now the capped reads are not informative,
    and the site's verdict rests on the reads that can show the cap."""
    LRAA_Globals.config["TSS_cap_signature"] = "on"
    LRAA_Globals.config["TSS_cap_G_baseline"] = 0
    LRAA_Globals.config["require_cap_for_new_TSS"] = False  # the counts, not the gate
    sg = _graph("A" * 999 + "G" + "A" * 1000)
    counter = defaultdict(lambda: defaultdict(float))
    counter[1000][(0, 1, True)] = 60  # capped, G aligned
    counter[1001][(0, 0, True)] = 40  # uncapped
    t = TSS("chr1", 1001, 1001, "+", 100)
    sg._assign_TSS_cap_counts("chr1", "+", counter, [t], 50)
    assert t._cap_informative == pytest.approx(40)
    assert t._cap_marked == 0

    # a site whose capped reads show their G (genomic base 5' of the TSS is not G)
    sg2 = _graph("A" * 2000)
    c2 = defaultdict(lambda: defaultdict(float))
    c2[1001][(1, 0, True)] = 60
    c2[1001][(0, 0, True)] = 40
    t2 = TSS("chr1", 1001, 1001, "+", 100)
    sg2._assign_TSS_cap_counts("chr1", "+", c2, [t2], 50)
    assert t2._cap_informative == pytest.approx(100)
    assert t2._cap_marked == pytest.approx(60)


def test_old_two_part_keys_still_read(restore_config):
    """(run, spliced) keys: no absorbable G recorded."""
    LRAA_Globals.config["TSS_cap_signature"] = "on"
    LRAA_Globals.config["TSS_cap_G_baseline"] = 0
    LRAA_Globals.config["require_cap_for_new_TSS"] = False
    sg = _graph("A" * 2000)
    c = defaultdict(lambda: defaultdict(float))
    c[1001][(1, True)] = 3
    c[1001][(0, True)] = 7
    t = TSS("chr1", 1001, 1001, "+", 10)
    sg._assign_TSS_cap_counts("chr1", "+", c, [t], 50)
    assert (t._cap_informative, t._cap_marked) == (pytest.approx(10), pytest.approx(3))


def test_decide_reads_absorb_keys_and_old_int_keys(restore_config):
    """The library baseline comes from starts with nothing absorbable; peaks are judged
    on informative starts only."""
    peaks = [(1000 + i * 1000, {(1, 0): 30, (0, 0): 10, (0, 1): 50}) for i in range(300)]
    peaks += [(900000 + i * 1000, {(0, 0): 40}) for i in range(300)]
    pc = {"chr1": {"+": {"off_peak": {(0, 0): 900, (1, 0): 30, (0, 1): 500}, "peaks": peaks, "n_starts": None}}}
    baseline, active, st = T.decide(pc)
    assert baseline == 0 and active
    assert st["capped_mode_median"] == pytest.approx(0.75)  # 30 / (30 + 10)
    old = {"chr1": {"+": {"off_peak": {0: 900, 1: 30}, "peaks": [(p, {1: 30, 0: 10}) for p, _ in peaks[:300]] + peaks[300:], "n_starts": None}}}
    assert T.decide(old)[0] == 0


def test_scan_table_round_trip_with_absorb_columns(tmp_path, restore_config):
    pc = {"chr1": {"+": {"off_peak": {(0, 0): 9, (1, 0): 2, (0, 1): 5}, "peaks": [(1000, {(1, 0): 3, (0, 2): 4})], "n_starts": None}}}
    f = str(tmp_path / "scan.tsv.gz")
    T.write_scan_table(f, pc)
    back = T.read_scan_table(f)
    assert back["chr1"]["+"]["off_peak"] == {(0, 0): 9, (1, 0): 2, (0, 1): 5}
    assert back["chr1"]["+"]["peaks"] == [(1000, {(1, 0): 3, (0, 2): 4})]
