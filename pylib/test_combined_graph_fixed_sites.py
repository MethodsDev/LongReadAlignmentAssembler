#!/usr/bin/env python3
"""
combined_graph_fixed_sites: the combined graph (sg_all) takes its TSS/PolyA sites from
the ME graph, plus SE-model termini the ME graph has no site near, instead of calling
and filtering them again from all reads.

Why: re-running the site filters on the larger read set reversed the ME graph's
verdicts. Measured on 40 minigenomes (cluY): of ~300 distinct ME sites missing from
sg_all, 217 were removed by the 5% site-share rule re-applied with unspliced reads in
the denominator, and only ~28 by position drift.
"""

import importlib.machinery
import importlib.util
import os
from collections import defaultdict

import pytest

import LRAA_Globals
from GenomeFeature import PolyAsite, TSS
from Splice_graph import Splice_graph
from Transcript import Transcript


@pytest.fixture(autouse=True)
def _defaults(monkeypatch):
    monkeypatch.setitem(LRAA_Globals.config, "infer_TSS", True)
    monkeypatch.setitem(LRAA_Globals.config, "infer_PolyA", True)
    monkeypatch.setitem(LRAA_Globals.config, "max_dist_between_alt_TSS_sites", 50)
    monkeypatch.setitem(LRAA_Globals.config, "max_dist_between_alt_polyA_sites", 50)
    monkeypatch.setattr(LRAA_Globals, "DEBUG", False)


def _load_lraa_script():
    here = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    loader = importlib.machinery.SourceFileLoader(
        "lraa_script_fixed_sites", os.path.join(here, "LRAA")
    )
    spec = importlib.util.spec_from_loader(loader.name, loader)
    module = importlib.util.module_from_spec(spec)
    loader.exec_module(module)
    return module


def test_option_default_off():
    assert LRAA_Globals.config["combined_graph_fixed_sites"] is False


def _graph_with(fixed):
    sg = Splice_graph()
    sg._fixed_sites = fixed
    return sg


def test_fixed_sites_keep_position_and_recount_support():
    src_tss = TSS("c", 100, 100, "+", 10)
    src_tss.set_cap_counts(8, 6)
    src_tss.cluster_kept = ["3", "7"]
    src_pa = PolyAsite("c", 500, 500, "+", 40)
    src_pa.set_pas_provisional()
    minus = TSS("c", 900, 900, "-", 99)
    sg = _graph_with({"TSS": [src_tss, minus], "POLYA": [src_pa]})

    TSS_counter = defaultdict(int, {98: 5, 100: 20, 140: 3, 200: 50})
    polyA_counter = defaultdict(int, {470: 2, 495: 1})
    sg._incorporate_fixed_sites("c", "+", TSS_counter, polyA_counter)

    assert [t.get_coords()[0] for t in sg._TSS_objs] == [100]  # minus-strand site skipped
    t = sg._TSS_objs[0]
    assert t is not src_tss  # a fresh node for this graph
    assert t.get_read_support() == 28  # 5+20+3 within 50 bp; 200 is out of range
    assert (t._cap_informative, t._cap_marked) == (8, 6)
    assert t.cluster_kept == ["3", "7"]

    p = sg._PolyA_objs[0]
    assert p.get_coords()[0] == 500
    # all-read recount (3) below its own graph's support (40): keeps 40
    assert p.get_read_support() == 40
    assert p.is_pas_provisional()


def test_read_end_goes_to_nearest_site_only():
    a = TSS("c", 100, 100, "+", 1)
    b = TSS("c", 130, 130, "+", 1)
    sg = _graph_with({"TSS": [a, b], "POLYA": []})
    sg._incorporate_fixed_sites("c", "+", defaultdict(int, {110: 4, 125: 6}), defaultdict(int))
    support = {t.get_coords()[0]: t.get_read_support() for t in sg._TSS_objs}
    assert support == {100: 4, 130: 6}


def test_second_bam_adds_no_duplicate_sites():
    a = TSS("c", 100, 100, "+", 5)
    sg = _graph_with({"TSS": [a], "POLYA": []})
    sg._incorporate_fixed_sites("c", "+", defaultdict(int, {100: 9}), defaultdict(int))
    sg._incorporate_fixed_sites("c", "+", defaultdict(int, {100: 9}), defaultdict(int))
    assert len(sg._TSS_objs) == 1


def test_move_terminal_coords_keeps_introns():
    t = Transcript("c", [[100, 200], [300, 400]], "+")
    t.move_terminal_coords(90, 420)
    assert t.get_exon_segments() == [[90, 200], [300, 420]]
    assert t.get_coords() == (90, 420) or list(t.get_coords()) == [90, 420]


class _SE:
    """A single-exon model with flagged ends, as the SE pass leaves them."""

    def __init__(self, lend, rend, tss, polya):
        self.t = Transcript("c", [[lend, rend]], "+")
        self.t.has_TSS = lambda: tss
        self.t.has_PolyA = lambda: polya


def test_combine_absorbs_near_SE_sites_and_moves_SE_ends():
    lraa = _load_lraa_script()
    ME_sites = {"TSS": [TSS("c", 1000, 1000, "+", 50)],
                "POLYA": [PolyAsite("c", 2000, 2000, "+", 50)]}
    se1 = _SE(1010, 1990, True, True)   # both ends within 25 bp of ME sites
    se2 = _SE(5000, 5400, True, True)   # its own locus
    se3 = _SE(1040, 1500, True, False)  # TSS 40 bp from the ME TSS: not absorbed
    SE_sites = {
        "TSS": [TSS("c", 1010, 1010, "+", 5), TSS("c", 5000, 5000, "+", 5),
                TSS("c", 1040, 1040, "+", 5), TSS("c", 7000, 7000, "+", 5)],
        "POLYA": [PolyAsite("c", 1990, 1990, "+", 5), PolyAsite("c", 5400, 5400, "+", 5)],
    }
    combined = lraa._combine_ME_SE_sites(
        "c", "+", ME_sites, SE_sites, [se1.t, se2.t, se3.t]
    )
    tss = sorted(s.get_coords()[0] for s in combined["TSS"])
    pa = sorted(s.get_coords()[0] for s in combined["POLYA"])
    # 1010 absorbed into 1000; 7000 is no SE model's end; 1040 is 40 bp away (> 25)
    assert tss == [1000, 1040, 5000]
    assert pa == [2000, 5400]
    assert list(se1.t.get_coords()) == [1000, 2000]
    assert list(se2.t.get_coords()) == [5000, 5400]
    assert list(se3.t.get_coords()) == [1040, 1500]
    origin = {s.get_coords()[0]: s.site_origin for s in combined["TSS"]}
    assert origin == {1000: "ME", 1040: "SE", 5000: "SE"}


class _Node:
    def __init__(self, origin=None):
        self.site_origin = origin


class _SG:
    def __init__(self, nodes):
        self.nodes = nodes

    def get_node_obj_via_id(self, node_id):
        return self.nodes[node_id]


class _T:
    def __init__(self, path, n_exons):
        self.path = path
        self.n = n_exons

    def get_exon_segments(self):
        return [[0, 1]] * self.n

    def get_simple_path(self):
        return self.path

    def set_simple_path(self, p):
        self.path = p


def test_spliced_models_lose_SE_only_site_termini():
    lraa = _load_lraa_script()
    sg = _SG({"TSS:1": _Node("ME"), "TSS:2": _Node("SE"), "POLYA:3": _Node("SE"),
              "POLYA:4": _Node("ME"), "E:1": _Node(), "E:2": _Node()})
    spliced_se = _T(["TSS:2", "E:1", "E:2", "POLYA:3"], 2)
    spliced_me = _T(["TSS:1", "E:1", "E:2", "POLYA:4"], 2)
    unspliced = _T(["TSS:2", "E:1", "POLYA:3"], 1)
    lraa._unflag_spliced_models_at_SE_sites(sg, [spliced_se, spliced_me, unspliced], "c", "+")
    assert spliced_se.path == ["E:1", "E:2"]
    assert spliced_me.path == ["TSS:1", "E:1", "E:2", "POLYA:4"]
    assert unspliced.path == ["TSS:2", "E:1", "POLYA:3"]


# min_SE_to_overlapping_ME_support_ratio


@pytest.fixture
def _se_filter_on(monkeypatch):
    monkeypatch.setitem(LRAA_Globals.config, "min_SE_to_overlapping_ME_support_ratio", 0.05)


class _MP:
    def __init__(self, w):
        self.w = w

    def get_read_weight(self):
        return self.w


def _model(segments, support):
    t = Transcript("c", segments, "+")
    t.add_multipaths_evidence_assigned([_MP(support)])
    t.lighten()
    return t


def test_lighten_keeps_assembly_read_support(_se_filter_on):
    t = Transcript("c", [[100, 200]], "+")
    t.add_multipaths_evidence_assigned([_MP(3), _MP(4.5)])
    assert t.get_assembly_read_support() == 7.5
    t.lighten()
    assert t.get_multipaths_evidence_assigned() == []
    assert t.get_assembly_read_support() == 7.5


def test_lighten_records_nothing_with_the_filter_off(monkeypatch):
    monkeypatch.setitem(LRAA_Globals.config, "min_SE_to_overlapping_ME_support_ratio", 0)
    t = Transcript("c", [[100, 200]], "+")
    t.add_multipaths_evidence_assigned([object()])  # no get_read_weight: must not be called
    t.lighten()
    assert t.get_assembly_read_support() is None


def test_SE_models_filtered_by_overlapping_ME_support(_se_filter_on):
    lraa = _load_lraa_script()
    me_strong = _model([[1000, 1100], [2000, 2100]], 200)
    me_weak = _model([[1500, 1600], [2500, 2600]], 20)
    me_alone = _model([[8000, 8100], [9000, 9100]], 50)
    se_weak = _model([[1050, 1300]], 5)  # 2.5% of 200 (the strongest overlap): dropped
    se_ok = _model([[1550, 1700]], 12)  # 6% of 200: kept
    se_intron_weak = _model([[8300, 8500]], 1)  # in me_alone's intron, 2%: dropped
    se_no_me = _model([[5000, 5200]], 1)  # overlaps no ME model: kept
    se_ref = _model([[1950, 2050]], 1)  # overlaps a single-exon reference: kept
    ref = Transcript("c", [[1960, 2040]], "+")
    kept = lraa._filter_SE_by_overlapping_ME_support(
        [se_weak, se_ok, se_intron_weak, se_no_me, se_ref],
        [me_strong, me_weak, me_alone],
        [ref],
        0.05,
        "c",
        "+",
    )
    assert kept == [se_ok, se_no_me, se_ref]


def test_SE_model_without_recorded_support_is_kept(_se_filter_on):
    lraa = _load_lraa_script()
    me = _model([[1000, 1100], [2000, 2100]], 200)
    se = Transcript("c", [[1050, 1300]], "+")  # never had evidence attached
    assert se.get_assembly_read_support() is None
    assert lraa._filter_SE_by_overlapping_ME_support([se], [me], None, 0.05, "c", "+") == [se]
