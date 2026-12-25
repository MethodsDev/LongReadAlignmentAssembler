#!/usr/bin/env python3
"""
combined_graph_reuse_ME_graph: the combined pass keeps the ME pass's splice graph and
layers the SE models (and reference transcripts) into it, instead of rebuilding a graph
from all reads. The ME graph's sites and their verdicts stand; SE termini within half
the alt-site window of an ME site are absorbed into it (_combine_ME_SE_sites); a site
from the SE pass alone ends unspliced paths only.
"""

import importlib.machinery
import importlib.util
import os

import networkx as nx
import pytest

import LRAA_Globals
from GenomeFeature import Exon, Intron, PolyAsite, TSS
from LRAA import LRAA
from Splice_graph import Splice_graph
from Transcript import Transcript


@pytest.fixture(autouse=True)
def _defaults(monkeypatch):
    monkeypatch.setitem(LRAA_Globals.config, "infer_TSS", True)
    monkeypatch.setitem(LRAA_Globals.config, "infer_PolyA", True)
    monkeypatch.setitem(LRAA_Globals.config, "max_dist_between_alt_TSS_sites", 50)
    monkeypatch.setitem(LRAA_Globals.config, "max_dist_between_alt_polyA_sites", 50)
    monkeypatch.setitem(LRAA_Globals.config, "snap_models_to_adjacent_sites", False)
    monkeypatch.setattr(LRAA_Globals, "DEBUG", False)


def _load_lraa_script():
    here = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    loader = importlib.machinery.SourceFileLoader(
        "lraa_script_reuse_ME_graph", os.path.join(here, "LRAA")
    )
    spec = importlib.util.spec_from_loader(loader.name, loader)
    module = importlib.util.module_from_spec(spec)
    loader.exec_module(module)
    return module


def _me_graph():
    """An ME graph on '+': TSS@100 - E[100-200] - I[201-299] - E[300-400] - PolyA@400."""
    sg = Splice_graph()
    sg._contig_acc = "c"
    sg._contig_strand = "+"
    sg._contig_seq_len = 2000
    sg._contig_base_cov = [0] * 2001
    for i in list(range(100, 201)) + list(range(300, 401)):
        sg._contig_base_cov[i] = 10
    g = nx.DiGraph()
    e1 = Exon("c", 100, 200, "+", 10)
    intron = Intron("c", 201, 299, "+", 10)
    e2 = Exon("c", 300, 400, "+", 10)
    tss = TSS("c", 100, 100, "+", 30)
    pa = PolyAsite("c", 400, 400, "+", 40)
    g.add_edge(tss, e1)
    g.add_edge(e1, intron)
    g.add_edge(intron, e2)
    g.add_edge(e2, pa)
    sg._splice_graph = g
    sg._intron_objs = {"201:299": intron}
    sg._TSS_objs = [tss]
    sg._PolyA_objs = [pa]
    sg._finalize_splice_graph()
    return sg


def _exons(sg):
    return sorted(n.get_coords() for n in sg._splice_graph if type(n) == Exon)


def _node_at(sg, cls, pos):
    return next(
        n for n in sg._splice_graph if type(n) == cls and n.get_coords()[0] == pos
    )


def test_option_default_off():
    assert LRAA_Globals.config["combined_graph_reuse_ME_graph"] is False
    assert Splice_graph()._SE_only_site_ids == set()


def test_SE_model_in_new_locus_gets_exon_and_sites():
    sg = _me_graph()
    before = sg.site_snapshot()
    se = Transcript("c", [[1000, 1200]], "+")
    added = {"TSS": [TSS("c", 1000, 1000, "+", 7)],
             "POLYA": [PolyAsite("c", 1200, 1200, "+", 9)]}
    sg.layer_in_models([se], added)

    assert (1000, 1200) in _exons(sg)
    new_tss = _node_at(sg, TSS, 1000)
    new_pa = _node_at(sg, PolyAsite, 1200)
    assert new_tss.get_read_support() == 7 and new_pa.get_read_support() == 9
    assert {new_tss.get_id(), new_pa.get_id()} == sg._SE_only_site_ids
    # the ME graph's sites stand exactly as they were
    me_after = {s for s in sg.site_snapshot() if s[3] not in sg._SE_only_site_ids}
    assert me_after == before
    # a new component for the new locus; indexes rebuilt
    assert len(sg._components) == 2
    assert sg.get_node_obj_via_id(new_tss.get_id()) is new_tss


def test_SE_model_across_intron_becomes_retained_intron_route():
    sg = _me_graph()
    se = Transcript("c", [[150, 350]], "+")
    sg.layer_in_models([se], None)
    ex = _exons(sg)
    # fractured at 150 and 351, gap 201-299 filled
    assert ex == [(100, 149), (150, 200), (201, 299), (300, 350), (351, 400)]
    lraa = LRAA(sg)
    path = lraa._map_read_to_graph([[150, 350]])
    assert path is not None and "???" not in path
    coords = [sg.get_node_obj_via_id(n).get_coords() for n in path]
    assert coords == [(150, 200), (201, 299), (300, 350)]
    # the spliced route is untouched
    spliced = lraa._map_read_to_graph([[100, 200], [300, 400]])
    kinds = [type(sg.get_node_obj_via_id(n)).__name__ for n in spliced]
    assert kinds[0] == "TSS" and kinds[-1] == "PolyAsite" and "Intron" in kinds


def test_SE_only_site_ends_unspliced_paths_only():
    sg = _me_graph()
    # an SE-only PolyA inside the ME graph's second exon (as when no ME PolyA is near)
    se = Transcript("c", [[300, 350]], "+")
    added = {"TSS": [], "POLYA": [PolyAsite("c", 350, 350, "+", 12)]}
    sg.layer_in_models([se], added)
    se_pa = _node_at(sg, PolyAsite, 350)
    assert se_pa.get_id() in sg._SE_only_site_ids
    lraa = LRAA(sg)

    mono = lraa._map_read_to_graph([[300, 352]])
    assert se_pa.get_id() in mono  # unspliced: takes the SE site

    spliced = lraa._map_read_to_graph([[100, 200], [300, 352]])
    assert se_pa.get_id() not in spliced
    # it ends on the exon the site sits against, with no site node
    last = sg.get_node_obj_via_id(spliced[-1])
    assert type(last) == Exon and last.get_coords() == (300, 350)

    # a spliced model mapped like a read: never flagged from the SE-only site
    me_model = Transcript("c", [[100, 200], [300, 360]], "+")
    mapped = lraa.assign_transcripts_paths_in_graph([me_model])
    assert mapped == [me_model]
    assert me_model.has_TSS() and not me_model.has_PolyA()
    mono_model = Transcript("c", [[300, 360]], "+")
    lraa.assign_transcripts_paths_in_graph([mono_model], snap_terminals_for=[mono_model])
    assert mono_model.has_PolyA()
    assert list(mono_model.get_coords()) == [300, 350]  # snapped onto its site


def test_SE_polyA_endorsed_when_unspliced_reads_are_3prime_fragments_of_a_spliced_model():
    """An SE-only PolyA site that a spliced model ends at, with the unspliced model
    ending there inside that model's terminal exon, may end spliced paths too."""
    assert LRAA_Globals.config["combined_graph_SE_polyA_endorse_spliced"] is True
    sg = _me_graph()
    me_model = Transcript("c", [[100, 200], [300, 352]], "+")
    se = Transcript("c", [[310, 350]], "+")
    added = {"TSS": [], "POLYA": [PolyAsite("c", 350, 350, "+", 12)]}
    before = sg.site_snapshot()
    sg.layer_in_models([me_model, se], added)
    se_pa = _node_at(sg, PolyAsite, 350)
    assert se_pa.get_id() not in sg._SE_only_site_ids
    assert se_pa.get_id() in sg._SE_site_endorsed_ids
    # the ME graph's own sites are unchanged
    me_after = {s for s in sg.site_snapshot()
                if s[3] not in sg._SE_only_site_ids | sg._SE_site_endorsed_ids}
    assert me_after == before
    lraa = LRAA(sg)
    spliced = lraa._map_read_to_graph([[100, 200], [300, 350]])
    assert spliced[-1] == se_pa.get_id()
    mono = lraa._map_read_to_graph([[310, 350]])
    assert se_pa.get_id() in mono
    # the spliced model itself, ending 2 bp past the site, now ends flagged on it
    m2 = Transcript("c", [[100, 200], [300, 352]], "+")
    assert lraa.assign_transcripts_paths_in_graph([m2]) == [m2]
    assert m2.has_TSS() and m2.has_PolyA()


def test_SE_polyA_not_endorsed_without_a_matching_spliced_end_or_fragment():
    # the spliced model ends 60 bp away: not its site
    sg = _me_graph()
    sg.layer_in_models(
        [Transcript("c", [[100, 200], [300, 400]], "+"), Transcript("c", [[340, 340 + 0]], "+")],
        {"TSS": [], "POLYA": [PolyAsite("c", 340, 340, "+", 12)]},
    )
    assert _node_at(sg, PolyAsite, 340).get_id() in sg._SE_only_site_ids
    assert sg._SE_site_endorsed_ids == set()
    # the unspliced model reaches upstream of the spliced model's terminal exon
    sg = _me_graph()
    sg.layer_in_models(
        [Transcript("c", [[100, 200], [300, 352]], "+"), Transcript("c", [[150, 350]], "+")],
        {"TSS": [], "POLYA": [PolyAsite("c", 350, 350, "+", 12)]},
    )
    assert _node_at(sg, PolyAsite, 350).get_id() in sg._SE_only_site_ids
    # switched off
    sg = _me_graph()
    LRAA_Globals.config["combined_graph_SE_polyA_endorse_spliced"] = False
    try:
        sg.layer_in_models(
            [Transcript("c", [[100, 200], [300, 352]], "+"), Transcript("c", [[310, 350]], "+")],
            {"TSS": [], "POLYA": [PolyAsite("c", 350, 350, "+", 12)]},
        )
    finally:
        LRAA_Globals.config["combined_graph_SE_polyA_endorse_spliced"] = True
    assert _node_at(sg, PolyAsite, 350).get_id() in sg._SE_only_site_ids


def test_SE_end_absorbed_into_ME_site_adds_no_site():
    """The driver's absorb rule: the SE model's TSS 10 bp from the ME TSS moves onto it;
    no SE TSS is added; the model then ends flagged on the ME site."""
    lraa_script = _load_lraa_script()
    sg = _me_graph()
    me_tss = _node_at(sg, TSS, 100)
    se = Transcript("c", [[110, 190]], "+")
    se.has_TSS = lambda: True
    se.has_PolyA = lambda: False
    ME_graph_sites = {"TSS": [me_tss], "POLYA": [_node_at(sg, PolyAsite, 400)]}
    SE_sites = {"TSS": [TSS("c", 110, 110, "+", 4)], "POLYA": []}
    combined = lraa_script._combine_ME_SE_sites("c", "+", ME_graph_sites, SE_sites, [se])
    ids = {id(s) for k in ME_graph_sites for s in ME_graph_sites[k]}
    added = {k: [s for s in combined[k] if id(s) not in ids] for k in ("TSS", "POLYA")}
    assert added == {"TSS": [], "POLYA": []}
    assert list(se.get_coords()) == [100, 190]
    del se.has_TSS, se.has_PolyA

    sg.layer_in_models([se], added)
    assert sg._SE_only_site_ids == set()
    LRAA(sg).assign_transcripts_paths_in_graph([se], snap_terminals_for=[se])
    assert se.has_TSS() and se.get_simple_path()[0] == me_tss.get_id()


def test_spliced_reference_only_fractures():
    sg = _me_graph()
    ref = Transcript("c", [[120, 200], [300, 380]], "+")
    sg.layer_in_models([ref], None)
    assert _exons(sg) == [(100, 119), (120, 200), (300, 380), (381, 400)]
    # edges kept through the splits: TSS -> E(100-119) -> E(120-200) -> intron
    first = _node_at(sg, Exon, 100)
    assert type(next(iter(sg._splice_graph.predecessors(first)))) == TSS
    assert type(next(iter(sg._splice_graph.successors(_node_at(sg, Exon, 381))))) == PolyAsite


def test_minus_strand_sites_attach_at_the_right_ends():
    sg = Splice_graph()
    sg._contig_acc, sg._contig_strand, sg._contig_seq_len = "c", "-", 2000
    sg._contig_base_cov = [0] * 2001
    sg._splice_graph = nx.DiGraph()
    sg._splice_graph.add_node(Exon("c", 100, 200, "-", 5))
    sg._finalize_splice_graph()
    se = Transcript("c", [[500, 800]], "-")
    added = {"TSS": [TSS("c", 800, 800, "-", 3)],
             "POLYA": [PolyAsite("c", 500, 500, "-", 3)]}
    sg.layer_in_models([se], added)
    tss = _node_at(sg, TSS, 800)
    pa = _node_at(sg, PolyAsite, 500)
    assert [n.get_coords() for n in sg._splice_graph.predecessors(tss)] == [(500, 800)]
    assert [n.get_coords() for n in sg._splice_graph.successors(pa)] == [(500, 800)]


def test_fill_spans_cover_holes_without_fracturing():
    """combined_graph_reuse_ME_graph_SE_segments: SE graph segments fill only what no
    node covers; existing nodes keep their bounds."""
    assert LRAA_Globals.config["combined_graph_reuse_ME_graph_SE_segments"] is False
    sg = _me_graph()
    sg.layer_in_models([], None, fill_spans=[(150, 450), (600, 700)])
    assert _exons(sg) == [(100, 200), (201, 299), (300, 400), (401, 450), (600, 700)]
    lraa = LRAA(sg)
    path = lraa._map_read_to_graph([[120, 440]])
    coords = [sg.get_node_obj_via_id(n).get_coords() for n in path
              if type(sg.get_node_obj_via_id(n)) == Exon]
    assert coords == [(100, 200), (201, 299), (300, 400), (401, 450)]


class _SGStub:
    def __init__(self, se_only):
        self._SE_only_site_ids = set(se_only)

    def get_contig_acc(self):
        return "chr1"

    def get_contig_strand(self):
        return "+"


class _MP:
    def __init__(self, n):
        self._n = n

    def get_read_count(self):
        return self._n

    def get_read_weight(self):
        return float(self._n)


def _degradation_pair(se_only):
    import TranscriptFiltering

    def mk(tid, exons, path, n):
        t = Transcript("chr1", exons, "+")
        t.set_gene_id("g1")
        t.set_transcript_id(tid)
        t.set_simple_path(path)
        t.set_read_counts_assigned(n)
        return t

    container = mk("t.me", [[100, 150], [200, 250], [300, 400]],
                   ["E:1", "I:1", "E:2", "I:2", "E:3"], 2.0)
    se_model = mk("t.se", [[320, 410]], ["E:3", "POLYA:1"], 8.0)
    frac = {"t.me": {_MP(2): 1.0}, "t.se": {_MP(8): 1.0}}
    kept = TranscriptFiltering.prune_likely_degradation_products(
        [container, se_model], _SGStub(se_only), frac
    )
    return {t.get_transcript_id(): t for t in kept}


def test_spliced_container_does_not_adopt_an_SE_only_polyA():
    # default (no SE-only sites): the PolyA-less container absorbs the contained
    # single-exon model and takes its PolyA end
    kept = _degradation_pair([])
    assert set(kept) == {"t.me"} and kept["t.me"].has_PolyA()
    # SE-only site: the container keeps its own end, unflagged; the single-exon model
    # is not absorbed through the end-coordinate rule and keeps its site
    kept = _degradation_pair(["POLYA:1"])
    assert not kept["t.me"].has_PolyA()
    assert kept["t.me"].get_coords() == (100, 400)
    assert "t.se" in kept and kept["t.se"].has_PolyA()


def _minus_graph_isolated_polyA():
    """'-' strand ME graph with an exon E[100-200] and a kept PolyA at 300 that sat on
    no exon (an isolated node, as _incorporate_PolyAsites leaves it)."""
    sg = Splice_graph()
    sg._contig_acc, sg._contig_strand, sg._contig_seq_len = "c", "-", 2000
    sg._contig_base_cov = [0] * 2001
    g = nx.DiGraph()
    g.add_node(Exon("c", 100, 200, "-", 5))
    pa = PolyAsite("c", 300, 300, "-", 20)
    g.add_node(pa)
    sg._splice_graph = g
    sg._PolyA_objs = [pa]
    sg._finalize_splice_graph()
    return sg, pa


def test_isolated_ME_site_is_attached_by_a_layered_model():
    sg, pa = _minus_graph_isolated_polyA()
    before = sg.site_snapshot()
    se = Transcript("c", [[300, 600]], "-")  # its PolyA end absorbed onto the ME site
    sg.layer_in_models([se], None)
    assert sg.site_snapshot() == before  # same site, same support, same id
    assert [n.get_coords() for n in sg._splice_graph.successors(pa)] == [(300, 600)]
    lraa = LRAA(sg)
    assert lraa.assign_transcripts_paths_in_graph([se]) == [se]
    assert se.get_simple_path()[0] == pa.get_id() and se.has_PolyA()


def test_site_across_a_hole_is_dropped_not_made_a_spacer():
    """An isolated ME PolyA (300) that no layered model covers stays isolated; a read
    ending on it maps without the site instead of being discarded for a spacer."""
    sg, pa = _minus_graph_isolated_polyA()
    sg.layer_in_models([], None)  # nothing covers 300: the site stays isolated
    assert sg._splice_graph.degree(pa) == 0
    # a read ending exactly at the site, over a region no node covers except a new one
    sg2, pa2 = _minus_graph_isolated_polyA()
    se = Transcript("c", [[301, 600]], "-")
    sg2.layer_in_models([se], None)
    assert sg2._splice_graph.degree(pa2) == 0  # 300 is not covered by [301-600]
    lraa = LRAA(sg2)
    path = lraa._map_read_to_graph([[300, 600]])
    assert path is not None and pa2.get_id() not in path and "???" not in path
    sg2._reused_ME_graph = False  # without the check: the isolated site makes a spacer
    assert "???" in lraa._map_read_to_graph([[300, 600]])


def test_unattached_site_check_is_off_in_other_graphs():
    sg = _me_graph()
    assert not getattr(sg, "_reused_ME_graph", False)


def test_site_support_recounted_from_mapped_read_paths():
    """Option 2 (user, 2026-12-24): a site's support is the read weight of the reads whose
    path starts or ends on it, never lower than its own pass's count; models' cached counts
    follow."""
    lraa = _load_lraa_script()
    tss = TSS("c", 100, 100, "+", 10)
    pa_busy = PolyAsite("c", 900, 900, "+", 152)
    pa_quiet = PolyAsite("c", 950, 950, "+", 40)
    nodes = {n.get_id(): n for n in (tss, pa_busy, pa_quiet)}

    class _SG:
        _splice_graph = list(nodes.values())

        def get_node_obj_via_id(self, node_id):
            return nodes[node_id]

    class _MP:
        def __init__(self, path, w):
            self.path, self.w = path, w

        def get_simple_path(self):
            return self.path

        def get_read_weight(self):
            return self.w

    class _Pair:
        def __init__(self, mp):
            self.mp = mp

        def get_multipath_and_count(self):
            return self.mp, 1

    class _Counter:
        def __init__(self, mps):
            self.pairs = [_Pair(m) for m in mps]

        def get_all_MultiPathCountPairs(self):
            return self.pairs

    T, B, Q = tss.get_id(), pa_busy.get_id(), pa_quiet.get_id()
    counter = _Counter([
        _MP([T, "E:1", "E:2", B], 30.0),  # spliced, both ends on sites
        _MP(["E:2", B], 3500.0),  # unspliced 3' reads on the busy PolyA
        _MP(["E:2", Q], 5.0),  # fewer than the site's own count: kept at 40
        _MP(["E:1", "E:2"], 99.0),  # no site node
    ])
    t = Transcript("c", [[100, 400], [600, 900]], "+")
    t.set_simple_path([T, "E:1", "E:2", B])
    lraa._recount_sites_from_read_paths(_SG(), counter, [t], "c", "+")
    assert tss.get_read_support() == 30.0
    assert pa_busy.get_read_support() == 3530.0
    assert pa_quiet.get_read_support() == 40
    assert t.get_TSS_read_count() == 30
    assert t.get_PolyA_read_count() == 3530
