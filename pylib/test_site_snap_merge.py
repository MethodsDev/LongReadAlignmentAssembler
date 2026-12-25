#!/usr/bin/env python3
"""
Three options that keep a model's end on a TSS / PolyA site a few bases away:

- site_position_dense_window: a site's position is the tallest base of the densest
  read-end neighbourhood, not the tallest single base (stable across graph builds);
- merge_segment_breaks_near_sites: segment breaks left by input transcript ends within
  the alt-site window inward of a site no longer block merging unbranched segments;
- snap_models_to_adjacent_sites: assembled models take a site node directly against
  their terminal node within half the window, and their end moves out onto it.

All three are off by default; the defaults are checked here too.
"""

import networkx as nx
import pytest

import LRAA_Globals
from GenomeFeature import Exon, PolyAsite, TSS
from LRAA import LRAA
from Splice_graph import Splice_graph, aggregate_sites_within_window
from Transcript import Transcript


# CSK PolyA (PBMC minigenome), weighted read ends of the rebuilt graph (all reads):
# a broad cluster around 26171 with more reads, and a sharper one whose top base at
# 26196 is a little taller. 25 bp apart: one site under the 50 bp window.
CSK_REBUILD = {
    26157: 3.2, 26159: 5.3, 26160: 5.1, 26162: 16.7, 26163: 113.8, 26165: 63.5,
    26167: 26.0, 26168: 53.2, 26169: 24.2, 26170: 126.4, 26171: 291.9, 26172: 28.4,
    26182: 1.0, 26191: 1.7, 26192: 36.0, 26194: 32.4, 26195: 69.2, 26196: 334.4,
    26198: 100.1, 26199: 8.9,
}
# the assembly graph's read ends (multi-exon reads only)
CSK_ASSEMBLY = {
    26157: 3.2, 26159: 3.0, 26160: 1.0, 26162: 2.0, 26163: 19.6, 26165: 14.3,
    26167: 2.0, 26168: 4.0, 26169: 2.0, 26170: 29.0, 26171: 48.4, 26172: 7.9,
    26182: 1.0, 26192: 6.2, 26194: 7.1, 26195: 20.3, 26196: 31.9, 26198: 4.8,
}


@pytest.fixture(autouse=True)
def _defaults(monkeypatch):
    monkeypatch.setitem(LRAA_Globals.config, "show_progress_assign_transcripts", False)
    monkeypatch.setitem(LRAA_Globals.config, "site_grouping_nearest_peak", False)


def test_options_default_off():
    for key in (
        "site_position_dense_window",
        "merge_segment_breaks_near_sites",
        "snap_models_to_adjacent_sites",
    ):
        assert not LRAA_Globals.config[key]


# ---------------------------------------------------------------- site position


def test_tallest_base_flips_between_builds():
    assert aggregate_sites_within_window(CSK_ASSEMBLY, 50, 5, dense_window=0)[0][0] == 26171
    assert aggregate_sites_within_window(CSK_REBUILD, 50, 5, dense_window=0)[0][0] == 26196


@pytest.mark.parametrize("counts", [CSK_ASSEMBLY, CSK_REBUILD])
def test_dense_window_picks_the_same_base_in_both_builds(counts):
    sites = aggregate_sites_within_window(counts, 50, 5, dense_window=5)
    assert len(sites) == 1
    assert sites[0][0] == 26171
    # the site still takes every read end in the window
    assert sites[0][1] == pytest.approx(sum(counts.values()))


def test_dense_window_reads_config(monkeypatch):
    monkeypatch.setitem(LRAA_Globals.config, "site_position_dense_window", 5)
    assert aggregate_sites_within_window(CSK_REBUILD, 50, 5)[0][0] == 26171


def test_dense_window_off_keeps_legacy_result():
    # output of the unmodified function (the in-module test_aggregate_sites_within_window
    # in Splice_graph.py expects [15, 6] for the second site, but pytest does not collect
    # it and the function has returned [20, 5] since before this option)
    pos_counter = {10: 1, 15: 2, 20: 3, 40: 1, 45: 5, 50: 2, 75: 3}
    assert aggregate_sites_within_window(pos_counter, 5, 3, dense_window=0) == [
        [45, 8],
        [20, 5],
        [75, 3],
    ]


def test_dense_window_site_is_a_read_end_base():
    # windowed mass alone would centre between the clusters, on a base with no reads
    counts = {100: 10, 101: 10, 102: 10, 120: 25, 121: 4}
    pos = aggregate_sites_within_window(counts, 50, 5, dense_window=15)[0][0]
    assert pos in counts


def test_dense_window_separate_sites_stay_separate():
    counts = {100: 20, 101: 30, 300: 50, 302: 5}
    sites = aggregate_sites_within_window(counts, 50, 5, dense_window=5, return_members=True)
    assert sorted(s[0] for s in sites) == [101, 300]
    assert sorted(m for s in sites for m in s[2]) == sorted(counts)


# ---------------------------------------------------------------- segment merge


def _graph(strand, exons, sites, rend_bounds=(), lend_bounds=()):
    """Contiguous exon segments in a chain; each site hangs off the segment ending
    (PolyA on +, TSS on -) or starting (TSS on +, PolyA on -) at its position, as
    Splice_graph._incorporate_{TSS,PolyAsites} wires them."""
    sg = Splice_graph()
    sg._contig_acc = "chr1"
    sg._contig_strand = strand
    sg._contig_base_cov = [10] * 1000
    sg._splice_graph = nx.DiGraph()
    exon_objs = [Exon("chr1", l, r, strand, 10) for l, r in exons]
    for e in exon_objs:
        sg._splice_graph.add_node(e)
    for a, b in zip(exon_objs, exon_objs[1:]):
        sg._splice_graph.add_edge(a, b)
    for site in sites:
        pos = site.get_coords()[0]
        sg._splice_graph.add_node(site)
        right_end = (type(site) == PolyAsite) == (strand == "+")
        if right_end:
            e = next(x for x in exon_objs if x.get_coords()[1] == pos)
            sg._splice_graph.add_edge(e, site)
        else:
            e = next(x for x in exon_objs if x.get_coords()[0] == pos)
            sg._splice_graph.add_edge(site, e)
    sg._input_transcript_rend_boundaries = set(rend_bounds)
    sg._input_transcript_lend_boundaries = set(lend_bounds)
    return sg


def _exon_coords(sg):
    return sorted(n.get_coords() for n in sg._splice_graph.nodes if type(n) == Exon)


def _csk_like():
    # the CSK rebuild: model ends at 26167, 26171 and 26195; PolyA node at 26196 on a
    # 1 bp segment, GENCODE end at 26197; an intron acceptor at 25898
    polyA = PolyAsite("chr1", 196, 196, "+", 1343)
    exons = [(98, 167), (168, 171), (172, 195), (196, 196), (197, 197)]
    return _graph("+", exons, [polyA], rend_bounds={167, 171, 195, 197}), polyA


def test_breaks_left_by_model_ends_block_the_merge_by_default():
    sg, _ = _csk_like()
    sg._merge_neighboring_proximal_unbranched_exon_segments()
    assert _exon_coords(sg) == [(98, 167), (168, 171), (172, 195), (196, 196), (197, 197)]


def test_breaks_within_the_window_inward_of_a_site_merge(monkeypatch):
    monkeypatch.setitem(LRAA_Globals.config, "merge_segment_breaks_near_sites", True)
    sg, polyA = _csk_like()
    sg._merge_neighboring_proximal_unbranched_exon_segments()
    # every break in 146..195 goes; the segment now ends against the PolyA node
    assert _exon_coords(sg) == [(98, 196), (197, 197)]
    merged = next(n for n in sg._splice_graph.nodes if type(n) == Exon and n.get_coords() == (98, 196))
    assert polyA in set(sg._splice_graph.successors(merged))


def test_break_beyond_the_window_stays(monkeypatch):
    monkeypatch.setitem(LRAA_Globals.config, "merge_segment_breaks_near_sites", True)
    polyA = PolyAsite("chr1", 196, 196, "+", 50)
    exons = [(98, 140), (141, 196)]  # break at 140|141: 56 bp inward
    sg = _graph("+", exons, [polyA], rend_bounds={140})
    sg._merge_neighboring_proximal_unbranched_exon_segments()
    assert _exon_coords(sg) == [(98, 140), (141, 196)]


def test_minus_strand_polyA_merges_inward_to_the_right(monkeypatch):
    monkeypatch.setitem(LRAA_Globals.config, "merge_segment_breaks_near_sites", True)
    polyA = PolyAsite("chr1", 100, 100, "-", 50)
    exons = [(100, 120), (121, 300)]  # break 120|121 is 20 bp inward of the site
    sg = _graph("-", exons, [polyA], lend_bounds={121})
    sg._merge_neighboring_proximal_unbranched_exon_segments()
    assert _exon_coords(sg) == [(100, 300)]


def test_plus_strand_TSS_merges_inward_to_the_right(monkeypatch):
    monkeypatch.setitem(LRAA_Globals.config, "merge_segment_breaks_near_sites", True)
    tss = TSS("chr1", 100, 100, "+", 50)
    exons = [(100, 112), (113, 300)]
    sg = _graph("+", exons, [tss], lend_bounds={113})
    sg._merge_neighboring_proximal_unbranched_exon_segments()
    assert _exon_coords(sg) == [(100, 300)]


def test_break_outward_of_the_site_stays(monkeypatch):
    # a break downstream of a + strand PolyA site is not inward of it
    monkeypatch.setitem(LRAA_Globals.config, "merge_segment_breaks_near_sites", True)
    polyA = PolyAsite("chr1", 150, 150, "+", 50)
    exons = [(98, 150), (151, 170), (171, 260)]
    sg = _graph("+", exons, [polyA], rend_bounds={170})
    sg._merge_neighboring_proximal_unbranched_exon_segments()
    assert (151, 170) in _exon_coords(sg)


# ---------------------------------------------------------------- model snap


def _lraa_with_nodes(strand, nodes, path):
    splice_graph = Splice_graph()
    splice_graph._contig_acc = "chr1"
    splice_graph._contig_strand = strand
    splice_graph._node_id_to_node = {n.get_id(): n for n in nodes}
    lraa = LRAA(splice_graph)
    calls = []

    def fake_map(*args, **kwargs):
        calls.append(kwargs)
        p = list(path)
        if not kwargs.get("snap_nearby_boundary_features"):
            p = [x for x in p if not x.startswith(("POLYA:", "TSS:"))]
        return p

    lraa._map_read_to_graph = fake_map
    return lraa, calls


def _transcript(exons, strand):
    t = Transcript("chr1", exons, strand)
    t.set_transcript_id("draft")
    return t


def test_model_end_moves_out_onto_an_adjacent_site(monkeypatch):
    monkeypatch.setitem(LRAA_Globals.config, "snap_models_to_adjacent_sites", True)
    polyA = PolyAsite("chr1", 196, 196, "+", 1343)
    lraa, calls = _lraa_with_nodes("+", [polyA], ["E:1", "I:1", "E:2", polyA.get_id()])
    t = _transcript([[10, 50], [98, 171]], "+")

    lraa.assign_transcripts_paths_in_graph([t], snap_terminals_for=[t])

    assert calls[0]["snap_nearby_boundary_features"] is True
    assert calls[0]["right_soft_clipping"] == 0
    assert t.has_PolyA()
    assert t.get_exon_segments() == [[10, 50], [98, 196]]


def test_minus_strand_model_moves_out_onto_TSS(monkeypatch):
    monkeypatch.setitem(LRAA_Globals.config, "snap_models_to_adjacent_sites", True)
    tss = TSS("chr1", 280, 280, "-", 100)
    lraa, _ = _lraa_with_nodes("-", [tss], ["E:1", "I:1", "E:2", tss.get_id()])
    t = _transcript([[100, 150], [200, 260]], "-")

    lraa.assign_transcripts_paths_in_graph([t], snap_terminals_for=[t])

    assert t.has_TSS()
    assert t.get_exon_segments() == [[100, 150], [200, 280]]


def test_reference_models_get_no_snap(monkeypatch):
    monkeypatch.setitem(LRAA_Globals.config, "snap_models_to_adjacent_sites", True)
    polyA = PolyAsite("chr1", 196, 196, "+", 1343)
    lraa, calls = _lraa_with_nodes("+", [polyA], ["E:1", "I:1", "E:2", polyA.get_id()])
    t = _transcript([[10, 50], [98, 171]], "+")

    lraa.assign_transcripts_paths_in_graph([t])  # not named for snapping

    assert not calls[0]["snap_nearby_boundary_features"]
    assert not t.has_PolyA()
    assert t.get_exon_segments() == [[10, 50], [98, 171]]


def test_outward_move_limited_to_half_window(monkeypatch):
    # a node further out than half the window is not moved to (the adjacency snap
    # would not have put it there; this guards the coordinate move on its own)
    monkeypatch.setitem(LRAA_Globals.config, "snap_models_to_adjacent_sites", True)
    polyA = PolyAsite("chr1", 230, 230, "+", 50)
    lraa, _ = _lraa_with_nodes("+", [polyA], ["E:1", "I:1", "E:2", polyA.get_id()])
    t = _transcript([[10, 50], [98, 171]], "+")

    lraa.assign_transcripts_paths_in_graph([t], snap_terminals_for=[t])

    assert t.get_exon_segments() == [[10, 50], [98, 171]]


def test_snap_off_keeps_the_end(monkeypatch):
    polyA = PolyAsite("chr1", 196, 196, "+", 1343)
    lraa, calls = _lraa_with_nodes("+", [polyA], ["E:1", "I:1", "E:2", polyA.get_id()])
    t = _transcript([[10, 50], [98, 171]], "+")

    lraa.assign_transcripts_paths_in_graph([t], snap_terminals_for=[t])

    assert not calls[0]["snap_nearby_boundary_features"]
    assert not t.has_PolyA()
    assert t.get_exon_segments() == [[10, 50], [98, 171]]


def test_real_adjacency_snap_on_a_merged_graph(monkeypatch):
    # end to end through the real _map_read_to_graph: after the merge, a model ending
    # 25 bp short of the PolyA node maps onto the merged segment, which sits directly
    # against the node, and takes the site.
    monkeypatch.setitem(LRAA_Globals.config, "merge_segment_breaks_near_sites", True)
    monkeypatch.setitem(LRAA_Globals.config, "snap_models_to_adjacent_sites", True)
    sg, polyA = _csk_like()
    sg._merge_neighboring_proximal_unbranched_exon_segments()
    sg._finalize_splice_graph()
    lraa = LRAA(sg)
    t = _transcript([[98, 171]], "+")

    lraa.assign_transcripts_paths_in_graph([t], snap_terminals_for=[t])

    assert t.get_simple_path()[-1] == polyA.get_id()
    assert t.has_PolyA()
    assert t.get_exon_segments() == [[98, 196]]
