#!/usr/bin/env python3
"""intron_cell_clusters_guarantee (CellTypeIntrons): flag introns one cell cluster uses
much more than the remaining cells (PSI against the introns sharing a splice site), and
put back the best pre-filter carrier of each when the filters removed it."""

import pytest

import CellTypeIntrons
import LRAA_Globals
import SiteClusters
from Transcript import Transcript


@pytest.fixture(autouse=True)
def _cfg(monkeypatch):
    for k, v in {
        "intron_cell_clusters_min_reads": 5,
        "intron_cell_clusters_min_cells": 5,
        "intron_cell_clusters_min_dpsi": 0.2,
        "intron_cell_clusters_min_carrier_reads": 3,
        "site_cell_clusters_min_confidence_z": 3.09,
        "site_cell_clusters_eval_log": False,
    }.items():
        monkeypatch.setitem(LRAA_Globals.config, k, v)
    # a fake multipath carries its own per-cluster tally
    monkeypatch.setattr(SiteClusters, "mp_cluster_tally", lambda mp, clusters, cache: mp.tally)


def _tally(**per_cluster):
    """cluster=reads -> {cluster: [reads, weight, weight^2, cells]}, one cell per read."""
    return {
        c: [n, float(n), float(n), {f"{c}_{i}" for i in range(n)}]
        for c, n in per_cluster.items()
    }


class _Node:
    def __init__(self, coords):
        self.coords = coords

    def get_coords(self):
        return self.coords


class _SG:
    def __init__(self, introns):
        self.nodes = {f"I:{i}": _Node(c) for i, c in enumerate(introns)}
        self.ids = {c: f"I:{i}" for i, c in enumerate(introns)}

    def get_node_obj_via_id(self, node_id):
        return self.nodes[node_id]


class _MP:
    def __init__(self, path, tally, n=None):
        self.path, self.tally = path, tally
        self.n = n if n is not None else sum(v[0] for v in tally.values())

    def get_simple_path(self):
        return self.path

    def get_read_count(self):
        return self.n


class _Pair:
    def __init__(self, mp):
        self.mp = mp

    def get_multipath_and_count(self):
        return self.mp, self.mp.n


class _Counter:
    def __init__(self, mps):
        self.pairs = [_Pair(m) for m in mps]

    def get_all_MultiPathCountPairs(self):
        return self.pairs


SKIP = (201, 499)  # exon skip: shares both splice sites' partners below
INC1 = (201, 299)
INC2 = (401, 499)


def _switch_graph(b_skip=40, b_inc=4, t_skip=5, t_inc=60):
    """Cluster B skips the middle exon, cluster T includes it."""
    sg = _SG([SKIP, INC1, INC2])
    mps = [
        _MP(["E:1", sg.ids[SKIP], "E:3"], _tally(B=b_skip, T=t_skip)),
        _MP(["E:1", sg.ids[INC1], "E:2", sg.ids[INC2], "E:3"], _tally(B=b_inc, T=t_inc)),
    ]
    return sg, mps


def test_switch_flags_each_intron_in_its_own_cluster():
    sg, mps = _switch_graph()
    flagged, _ = CellTypeIntrons.flag_cell_type_introns(_Counter(mps), sg, {}, "c", "+")
    assert flagged[SKIP] == ["B"]
    assert flagged[INC1] == ["T"] and flagged[INC2] == ["T"]


def test_same_usage_in_every_cluster_flags_nothing():
    sg, mps = _switch_graph(b_skip=20, b_inc=20, t_skip=20, t_inc=20)
    assert CellTypeIntrons.flag_cell_type_introns(_Counter(mps), sg, {}, "c", "+")[0] == {}


def test_too_few_reads_or_cells_flags_nothing():
    sg, mps = _switch_graph(b_skip=4, b_inc=0, t_skip=0, t_inc=60)
    flagged, _ = CellTypeIntrons.flag_cell_type_introns(_Counter(mps), sg, {}, "c", "+")
    assert SKIP not in flagged  # 4 reads in B < 5


def test_intron_without_competitors_is_not_tested():
    sg = _SG([(201, 299)])
    mps = [_MP(["E:1", "I:0", "E:2"], _tally(B=50, T=1))]
    assert CellTypeIntrons.flag_cell_type_introns(_Counter(mps), sg, {}, "c", "+")[0] == {}


def _t(segs, tss=False, pa=False):
    t = Transcript("c", segs, "+")
    t.has_TSS = lambda: tss
    t.has_PolyA = lambda: pa
    return t


def _restore(final, pre, frac, intron_mps):
    return CellTypeIntrons.restore_best_carriers(
        final, pre, {SKIP: ["B"]}, intron_mps, frac, {}, "c", "+"
    )


def test_unexplained_reads_bring_back_the_full_length_carrier():
    full = _t([[100, 200], [500, 600]], tss=True, pa=True)  # carries SKIP, full length
    frag = _t([[150, 200], [500, 550]])  # carries SKIP, a fragment
    other = _t([[100, 200], [300, 400], [500, 600]])  # the inclusion form, kept
    mp_a = _MP([], _tally(B=6))  # SKIP reads, compatible with both carriers
    mp_b = _MP([], _tally(B=9))  # SKIP reads, only the fragment
    frac = {
        full.get_transcript_id(): {mp_a: 1.0},
        frag.get_transcript_id(): {mp_a: 0.0, mp_b: 1.0},
        other.get_transcript_id(): {},
    }
    out = _restore([other], [full, frag, other], frac, {SKIP: [mp_a, mp_b]})
    # full length wins over the fragment with more reads; one carrier is enough
    assert full in out and frag not in out
    assert full.get_meta()["cell_type_intron_kept"] == "201-499:B"


def test_reads_already_explained_by_a_kept_model_restore_nothing():
    full = _t([[100, 200], [500, 600]], tss=True, pa=True)
    frag = _t([[150, 200], [500, 550]])
    mp_a = _MP([], _tally(B=20))
    frac = {full.get_transcript_id(): {mp_a: 1.0}, frag.get_transcript_id(): {mp_a: 0.0}}
    out = _restore([full], [full, frag], frac, {SKIP: [mp_a]})
    assert out == [full] and "cell_type_intron_kept" not in full.get_meta()


def test_too_few_unexplained_reads_restore_nothing():
    full = _t([[100, 200], [500, 600]], tss=True, pa=True)
    mp_a = _MP([], _tally(B=2, T=40))  # 2 reads from the enriched cluster < 3
    frac = {full.get_transcript_id(): {mp_a: 1.0}}
    assert _restore([], [full], frac, {SKIP: [mp_a]}) == []


def test_small_unexplained_share_restores_nothing():
    """8 of 43 enriched-cluster reads unexplained (19% < 25%): the kept models carry the
    cell-type signal already."""
    kept = _t([[100, 200], [500, 600]], tss=True, pa=True)
    frag = _t([[150, 200], [500, 550]])
    mp_kept = _MP([], _tally(B=35))
    mp_frag = _MP([], _tally(B=8))
    frac = {kept.get_transcript_id(): {mp_kept: 1.0}, frag.get_transcript_id(): {mp_frag: 1.0}}
    assert _restore([kept], [kept, frag], frac, {SKIP: [mp_kept, mp_frag]}) == [kept]


def test_best_carrier_rule_restores_the_top_unique_carrier_even_if_reads_are_explained(monkeypatch):
    monkeypatch.setitem(LRAA_Globals.config, "intron_cell_clusters_restore_rule", "best_carrier")
    kept = _t([[150, 200], [500, 550]])  # a kept fragment explains the shared reads
    full = _t([[100, 200], [500, 600]], tss=True, pa=True)
    mp_shared = _MP([], _tally(B=30))
    mp_full = _MP([], _tally(B=7))  # unique to the full-length carrier
    frac = {kept.get_transcript_id(): {mp_shared: 1.0}, full.get_transcript_id(): {mp_shared: 0.0, mp_full: 1.0}}
    # the shared reads fit both models, so only the full-length carrier has unique reads
    out = _restore([kept], [kept, full], frac, {SKIP: [mp_shared, mp_full]})
    assert full in out and full.get_meta()["cell_type_intron_kept"] == "201-499:B"


def test_unknown_restore_rule_is_rejected(monkeypatch):
    monkeypatch.setitem(LRAA_Globals.config, "intron_cell_clusters_restore_rule", "bogus")
    with pytest.raises(ValueError):
        _restore([], [], {}, {})
