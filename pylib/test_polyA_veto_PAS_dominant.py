#!/usr/bin/env python3

"""The PAS exemption from the internal-priming PolyA veto (polyA_IP_veto_spare_PAS_*).

A read-derived PolyA candidate that looks internally primed is kept provisionally when a
PAS hexamer sits upstream (Splice_graph._incorporate_PolyA_objects). Once the graph
component is known, Splice_graph._resolve_PAS_provisional_PolyA keeps it only if it is
the component's best-supported PolyA site and has at least
polyA_IP_veto_spare_PAS_min_dominance times the support of the best site that was not
spared this way. Otherwise the veto applies after all.
"""

import networkx as nx
import pytest

import LRAA_Globals
import Splice_graph
from GenomeFeature import PolyAsite


# A-rich downstream of 1000 (+ strand), with AATAAA starting 25 nt upstream of it.
def _contig(with_pas=True):
    seq = ["C"] * 3000
    for i in range(1000, 1020):
        seq[i] = "A"  # genomic positions 1001..1020: the oligo-dT template
    if with_pas:
        for i, b in enumerate("AATAAA"):
            seq[975 - 1 + i] = b  # first base at 975 = offset -25
    return "".join(seq)


CLEAN = "C" * 3000


@pytest.fixture(autouse=True)
def _restore_config():
    keys = (
        "polyA_IP_veto_spare_PAS_dominant",
        "polyA_IP_veto_spare_PAS_min_dominance",
        "reject_internally_primed_polyA_sites",
        "spare_polyA_veto_at_known_3prime",
    )
    saved = {k: LRAA_Globals.config.get(k) for k in keys}
    saved_mode = LRAA_Globals.LRAA_MODE
    yield
    for k, v in saved.items():
        LRAA_Globals.config[k] = v
    LRAA_Globals.LRAA_MODE = saved_mode


def _sg(contig_seq, restrict=None, known=None):
    sg = Splice_graph.Splice_graph()
    sg._contig_seq_str = contig_seq
    sg._contig_acc = "chr1"
    sg._contig_strand = "+"
    sg._restrict_splice_type = restrict
    sg._reference_three_prime_ends = sorted(known) if known else []
    sg._splice_graph = nx.DiGraph()
    return sg


def _incorporate(sg, counter, from_reads=True):
    sg._incorporate_PolyA_objects("chr1", "+", counter, from_reads=from_reads)
    return {obj.get_coords()[0]: obj for obj in sg._PolyA_objs}


# ---------------------------------------------------------- identification stage


def test_defaults_are_on_with_dominance_5():
    assert LRAA_Globals.config["polyA_IP_veto_spare_PAS_dominant"] is True
    assert LRAA_Globals.config["polyA_IP_veto_spare_PAS_min_dominance"] == 5


def test_a_PAS_site_is_kept_provisionally():
    sites = _incorporate(_sg(_contig()), {1000: 40})
    assert list(sites) == [1000]
    assert sites[1000].is_pas_provisional()


def test_no_PAS_is_vetoed_as_before():
    assert _incorporate(_sg(_contig(with_pas=False)), {1000: 40}) == {}


def test_key_false_restores_the_veto():
    LRAA_Globals.config["polyA_IP_veto_spare_PAS_dominant"] = False
    assert _incorporate(_sg(_contig()), {1000: 40}) == {}


def test_reference_endorsement_takes_precedence():
    LRAA_Globals.config["spare_polyA_veto_at_known_3prime"] = True
    sites = _incorporate(_sg(_contig(), known=[1000]), {1000: 40})
    assert list(sites) == [1000]
    assert not sites[1000].is_pas_provisional()


def test_deferred_policy_graph_keeps_the_site_unflagged():
    """SE graph under spliced_only: the veto never deletes there, so nothing is provisional
    and the site is not subject to the dominance rule."""
    LRAA_Globals.config["reject_internally_primed_polyA_sites"] = "spliced_only"
    sites = _incorporate(_sg(_contig(), restrict="SE"), {1000: 40})
    assert list(sites) == [1000]
    assert not sites[1000].is_pas_provisional()


def test_clean_context_site_is_never_provisional():
    sites = _incorporate(_sg(CLEAN), {1000: 40})
    assert not sites[1000].is_pas_provisional()


@pytest.mark.parametrize("mode", ["ID", "MERGE", "QUANT-ONLY"])
def test_input_derived_sites_are_unaffected(mode):
    """from_reads=False (reference / merge inputs) are never vetoed, hence never provisional."""
    LRAA_Globals.LRAA_MODE = mode
    sites = _incorporate(_sg(_contig()), {1000: 40}, from_reads=False)
    assert list(sites) == [1000]
    assert not sites[1000].is_pas_provisional()


# ---------------------------------------------------------- component stage


def _component(sg, sites):
    """sites: list of (position, count, provisional)."""
    objs = []
    for pos, count, prov in sites:
        obj = PolyAsite("chr1", pos, pos, "+", count)
        obj.set_pas_provisional(prov)
        sg._PolyA_objs.append(obj)
        sg._splice_graph.add_node(obj)
        objs.append(obj)
    return objs


def _kept_after_component(sites):
    sg = _sg(CLEAN)
    objs = _component(sg, sites)
    sg._eliminate_low_support_PolyA(list(sg._splice_graph.nodes))
    kept = {o.get_coords()[0] for o in sg._PolyA_objs}
    assert kept == {o.get_coords()[0] for o in sg._splice_graph.nodes}
    return kept


def test_kept_when_top_and_at_least_5x():
    assert _kept_after_component([(1000, 500, True), (2000, 100, False)]) == {1000, 2000}


def test_removed_when_not_top():
    assert _kept_after_component([(1000, 100, True), (2000, 500, False)]) == {2000}


def test_removed_when_top_but_under_5x():
    assert _kept_after_component([(1000, 499, True), (2000, 100, False)]) == {2000}


def test_kept_when_it_is_the_only_site():
    assert _kept_after_component([(1000, 3, True)]) == {1000}


def test_two_provisional_sites_only_the_top_stays():
    assert _kept_after_component([(1000, 500, True), (1500, 50, True)]) == {1000}


def test_dominance_zero_means_top_site_is_enough():
    LRAA_Globals.config["polyA_IP_veto_spare_PAS_min_dominance"] = 0
    assert _kept_after_component([(1000, 200, True), (2000, 100, False)]) == {1000, 2000}


def test_non_provisional_sites_untouched_by_the_rule():
    """Without provisional sites the component step is the usual iso-fraction pruning."""
    assert _kept_after_component([(1000, 100, False), (2000, 500, False)]) == {1000, 2000}


def test_end_to_end_identification_then_component():
    """Provisional at identification, then judged against the component's other site."""
    sg = _sg(_contig())
    _incorporate(sg, {1000: 500, 2500: 60})
    sg._splice_graph.add_nodes_from(sg._PolyA_objs)
    sg._eliminate_low_support_PolyA(list(sg._splice_graph.nodes))
    assert sorted(o.get_coords()[0] for o in sg._PolyA_objs) == [1000, 2500]

    sg = _sg(_contig())
    _incorporate(sg, {1000: 200, 2500: 60})
    sg._splice_graph.add_nodes_from(sg._PolyA_objs)
    sg._eliminate_low_support_PolyA(list(sg._splice_graph.nodes))
    assert sorted(o.get_coords()[0] for o in sg._PolyA_objs) == [2500]


# ------------------------------------------------- PolyA_IP_spared on the models


def test_spared_site_names_its_reason():
    site = PolyAsite("chr1", 1000, 1000, "+", 50)
    assert site.get_ip_spared() is None
    site.set_pas_provisional()
    assert site.get_ip_spared() == PolyAsite.IP_SPARED_PAS_DOMINANT == "PAS_dominant"
    assert PolyAsite.IP_SPARED_ATTR == "PolyA_IP_spared"


def _model(exons, spared=None):
    from Transcript import Transcript

    t = Transcript("chr1", exons, "+")
    t.set_gene_id("g1")
    t.set_transcript_id("t.{}".format(len(exons)))
    t.set_simple_path(["n1"])
    t._imported_has_POLYA = True
    if spared:
        t.set_polyA_IP_spared(spared)
    return t


def test_spared_models_keep_both_attributes_and_survive_the_filter():
    import TranscriptFiltering

    contig = _contig()  # A-rich after 1000, AATAAA upstream
    spared = _model([[900, 1000]], PolyAsite.IP_SPARED_PAS_DOMINANT)
    plain = _model([[800, 850], [900, 1000]])
    plain.set_transcript_id("t.plain")
    kept = TranscriptFiltering.filter_internally_primed_transcripts(
        [spared, plain], contig, "+", known_transcripts=None,
        restrict_filter_to_monoexonic=False,
    )
    # the monoexonic spared model stays; the unspared A-rich one goes
    assert kept == [spared]
    gtf = spared.to_GTF_format()
    assert 'InternalPriming "True"' in gtf
    assert 'PolyA_IP_spared "PAS_dominant"' in gtf


def test_spared_attribute_round_trips_through_a_gtf(tmp_path):
    from Transcript import GTF_contig_to_transcripts

    gtf_path = tmp_path / "s.gtf"
    gtf_path.write_text(
        'chr1\tLRAA\ttranscript\t900\t1000\t.\t+\t.\tgene_id "g1"; transcript_id "t1"; '
        'PolyA "True"; InternalPriming "True"; PolyA_IP_spared "PAS_dominant";\n'
        'chr1\tLRAA\texon\t900\t1000\t.\t+\t.\tgene_id "g1"; transcript_id "t1";\n'
    )
    (t,) = GTF_contig_to_transcripts.parse_GTF_to_Transcripts(str(gtf_path))["chr1"]
    assert t.get_polyA_IP_spared() == "PAS_dominant"
    assert t.to_GTF_format().count('PolyA_IP_spared "PAS_dominant"') == 1


def test_spared_reason_survives_lightening_before_the_gtf_is_written():
    """Real runs lighten transcripts (drop the multipath) before writing the GTF; the
    reason must already be on the transcript by then."""
    import MultiPath

    site = PolyAsite("chr1", 1000, 1000, "+", 50)
    site.set_pas_provisional()

    class _SG:
        def get_contig_acc(self):
            return "chr1"

        def get_contig_strand(self):
            return "+"

        def get_node_obj_via_id(self, node_id):
            assert node_id == site.get_id()
            return site

    class _MP:
        def get_splice_graph(self):
            return _SG()

        def get_exon_segments(self):
            return [[900, 1000]]

        def get_simple_path(self):
            return ["E:1", site.get_id()]

        def get_read_weight(self):
            return 1.0

    t = MultiPath.MultiPath.toTranscript(_MP())
    t.set_gene_id("g1")
    t.set_transcript_id("t1")
    t.lighten()
    assert t._multipath is None
    assert t.get_polyA_IP_spared() == "PAS_dominant"
    assert 'PolyA_IP_spared "PAS_dominant"' in t.to_GTF_format()
