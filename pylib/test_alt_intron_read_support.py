#!/usr/bin/env python3

"""min_reads_retain_alt_intron: a low-frequency intron with enough reads stays in the
discovery splice graph; a quant-only graph prunes it as before."""

import sys
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT / "pylib") not in sys.path:
    sys.path.insert(0, str(REPO_ROOT / "pylib"))

import LRAA_Globals
from GenomeFeature import Intron
from Splice_graph import Splice_graph


def _standing_introns(alt_reads, quant_mode=False, top_reads=10000, chain_reads=None):
    sg = Splice_graph()
    sg._contig_acc, sg._contig_strand, sg._quant_mode = "chrT", "+", quant_mode
    for rend, reads in ((500, top_reads), (900, alt_reads)):
        sg._intron_objs[f"100:{rend}"] = Intron("chrT", 100, rend, "+", reads)
    sg._intron_best_chain_support[(100, 900)] = (
        alt_reads if chain_reads is None else chain_reads
    )
    sg._prune_spurious_introns_shared_boundary("left")
    return set(sg._intron_objs)


BOTH = {"100:500", "100:900"}


def test_defaults():
    config = LRAA_Globals.config
    assert config["min_FSM_reads_retain_isoform"] == 5
    assert config["min_FSM_frac_retain_isoform"] == 0.0005
    assert config["FSM_retain_excludes_ISM"] is True
    assert config["min_reads_retain_alt_intron"] == 5
    assert config["min_frac_retain_alt_intron"] == 0.0005
    assert config["retain_alt_intron_requires_shared_chain"] is True
    assert config["degradation_prune_requires_shared_introns"] is True


def test_read_count_and_fraction_must_both_be_met():
    assert _standing_introns(5) == BOTH
    assert _standing_introns(4) == {"100:500"}
    # 5 reads are below 0.05% of 100,000
    assert _standing_introns(5, top_reads=100000) == {"100:500"}
    assert _standing_introns(50, top_reads=100000) == BOTH


def test_quant_mode_prunes_as_before():
    assert _standing_introns(5, quant_mode=True) == {"100:500"}


def test_reads_must_share_one_chain(monkeypatch):
    assert _standing_introns(20, chain_reads=4) == {"100:500"}
    assert _standing_introns(20, chain_reads=5) == BOTH
    monkeypatch.setitem(
        LRAA_Globals.config, "retain_alt_intron_requires_shared_chain", False
    )
    assert _standing_introns(20, chain_reads=4) == BOTH


def test_zero_disables(monkeypatch):
    monkeypatch.setitem(LRAA_Globals.config, "min_reads_retain_alt_intron", 0)
    assert _standing_introns(5) == {"100:500"}
