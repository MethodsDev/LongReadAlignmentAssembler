#!/usr/bin/env python3
"""The single-exon graph's rules (SEGraphRules): its reads, its polyA sites, the paths its
isoforms are built from, and the end evidence a single-exon model must show."""

import random
import sys
from pathlib import Path

import intervaltree
import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))

import LRAA_Globals
import Splice_graph  # first: it and Pretty_alignment_manager import each other
import SEGraphRules as R
import TranscriptFiltering
from GenomeFeature import PolyAsite
from Transcript import Transcript


@pytest.fixture(autouse=True)
def config(monkeypatch):
    monkeypatch.setattr(LRAA_Globals, "LRAA_MODE", "ID")

    def set_(**kv):
        for k, v in kv.items():
            monkeypatch.setitem(LRAA_Globals.config, k, v)

    set_(TSS_cap_signature="on", TSS_cap_G_baseline=0)
    return set_


class _Read:
    def __init__(self, lend, rend, weight=1.0, G_run=0):
        self.span, self.weight, self.five_prime_G_run = (lend, rend), weight, G_run
        self.orig_left_soft_clipping = self.orig_right_soft_clipping = G_run

    def get_alignment_span(self):
        return self.span

    def get_normalization_weight(self):
        return self.weight


class _Graph:
    _contig_acc, _contig_strand, _restrict_splice_type = "chr1", "+", "SE"
    _SE_read_encapsulation_mask = ()

    def __init__(self, depth=None):
        self._contig_base_cov = np.zeros(5001) if depth is None else depth
        self._TSS_objs = []

    def _reference_endorses_polyA_site(self, pos):
        return False


def _model(exons, TSS=False, polyA=False, signal=None, support=100, spared=None, polyA_reads=0):
    t = Transcript("chr1", [list(e) for e in exons], "+")
    t.set_gene_id("g")
    t.set_transcript_id("t")
    t.set_boundary_annotations((TSS, polyA, None, polyA_reads or None))
    t.set_polyA_signal(signal, -20 if signal else None)
    t._assembly_read_support = support
    t.set_read_counts_assigned(support)
    if spared:
        t.set_polyA_IP_spared(spared)
    return t


# --------------------------------------------------------------- the graph's reads


def test_depth_sums_match_a_per_base_count():
    rng = random.Random(1)
    blocks = [
        (a, a + rng.randint(0, 300), rng.choice([1.0, 2.5, 40.0]))
        for a in (rng.randint(1_000_000, 1_002_000) for _ in range(300))
    ]
    base = np.zeros(1_003_000)
    for a, b, w in blocks:
        base[a : b + 1] += w
    spans = [(a, a + rng.randint(0, 900)) for a in (rng.randint(999_000, 1_002_500) for _ in range(200))]
    got = R._Depth(blocks).total(*zip(*spans))
    assert np.allclose(got, [base[a : b + 1].sum() for a, b in spans], atol=1e-3)
    assert R._Depth([]).total([5], [9])[0] == 0


def _exemption(monkeypatch, reads, spliced, exon):
    monkeypatch.setattr(R, "_spliced_blocks", lambda bam, sg: spliced)
    tree = intervaltree.IntervalTree()
    tree[exon[0] : exon[1] + 1] = True
    return R.read_mask_exemption(_Graph(), reads, "bam", tree)


def test_deep_unspliced_reads_leaving_the_exon_are_kept(monkeypatch):
    reads = [_Read(1000, 2000) for _ in range(100)]
    assert _exemption(monkeypatch, reads, [(900, 1700, 10.0)], (900, 1700))(1000, 2000)
    assert not _exemption(monkeypatch, reads, [(900, 1700, 40.0)], (900, 1700))(1000, 2000)


def test_a_read_contained_in_a_spliced_exon_needs_a_capped_start(monkeypatch):
    spliced, exon = [(900, 2100, 1.0)], (900, 2100)
    plain = [_Read(1000, 2000) for _ in range(100)]
    capped = [_Read(1000, 2000, G_run=1) for _ in range(100)]
    assert not _exemption(monkeypatch, plain, spliced, exon)(1000, 2000)
    assert _exemption(monkeypatch, capped, spliced, exon)(1000, 2000)


def test_no_exemption_when_off_or_merging(monkeypatch, config):
    reads = [_Read(1000, 2000)]
    config(SE_graph_min_depth_ratio_over_spliced=None)
    assert _exemption(monkeypatch, reads, [], (900, 1700)) is None
    config(SE_graph_min_depth_ratio_over_spliced=5)
    monkeypatch.setattr(LRAA_Globals, "LRAA_MODE", "MERGE")
    assert _exemption(monkeypatch, reads, [], (900, 1700)) is None


# --------------------------------------------------------------- its polyA sites


def test_a_site_few_of_the_passing_reads_end_at_is_weak():
    sg = _Graph(np.full(5001, 1000.0))
    few, many = (PolyAsite("chr1", p, p, "+", n) for p, n in ((2000, 50), (3000, 200)))
    assert R.weak_polyA_sites(sg, [few, many]) == [few]
    sg._raw_base_cov = np.full(5001, 100.0)  # judged before the background came off
    assert R.weak_polyA_sites(sg, [few, many]) == []
    sg._restrict_splice_type = "ME"
    sg._raw_base_cov = None
    assert R.weak_polyA_sites(sg, [few]) == []


def test_best_spliced_site_over_a_position():
    sg = _Graph()
    sg._SE_read_encapsulation_mask = [
        _model([(100, 300), (900, 1500)], polyA=True, polyA_reads=70),
        _model([(100, 300), (900, 1210)], polyA=True, polyA_reads=500),  # the site itself
        _model([(100, 300), (900, 1600)], polyA_reads=900),  # no polyA site
        _model([(3000, 3300), (3900, 4500)], polyA=True, polyA_reads=800),  # elsewhere
    ]
    assert R.best_spliced_polyA_support(sg, 1200) == 70


# --------------------------------------------------------------- the end evidence


def _evidence(depth=None, caps=()):
    e = R.EndEvidence(_Graph(depth))
    e.cap_frac = dict(caps)
    return e


def _kept(model, evidence, *spliced):
    return any(t is model for t in R.filter_by_end_evidence([model, *spliced], evidence))


STEP = np.concatenate((np.full(2001, 100.0), np.zeros(3000)))  # every read ends at 2000
FLAT = np.full(5001, 100.0)  # none does


def test_a_start_alone_must_be_well_capped_and_its_own():
    m = _model([(1000, 2000)], TSS=True)
    assert _kept(m, _evidence(FLAT, {1000: 0.9}))
    assert not _kept(m, _evidence(FLAT, {1000: 0.2}))
    assert not _kept(m, _evidence(FLAT, {1000: None}))
    same_start = _model([(1000, 1200), (3000, 3300)], support=50)
    assert not _kept(m, _evidence(FLAT, {1000: 0.9}), same_start)
    junk = _model([(1000, 1200), (3000, 3300)], support=5)
    assert _kept(m, _evidence(FLAT, {1000: 0.9}), junk)


def test_a_3prime_end_alone_needs_the_reads_to_stop_there():
    m = _model([(1000, 2000)], polyA=True)
    assert _kept(m, _evidence(STEP))
    assert not _kept(m, _evidence(FLAT))
    last_exon = _model([(100, 300), (900, 2400)])
    assert not _kept(m, _evidence(STEP), last_exon)
    around = _model([(100, 300), (3000, 3300)])  # m lies in its intron
    assert not _kept(m, _evidence(STEP), around)
    assert _kept(_model([(1000, 2000)], polyA=True, signal="AATAAA"), _evidence(STEP), around)


def test_both_ends_are_enough():
    assert _kept(_model([(1000, 2000)], TSS=True, polyA=True), _evidence(FLAT))


PRIMED = dict(polyA=True, signal="AATAAA", spared="PAS_dominant")


def _annotated(depth, *transcripts):
    e = _evidence(depth)
    e.set_annotation(transcripts)
    return e


def test_a_primed_end_needs_a_called_start_without_annotation(config):
    assert not _kept(_model([(1000, 2000)], **PRIMED), _evidence(STEP))
    assert not _kept(_model([(1000, 2000)], **PRIMED), _annotated(STEP))
    assert _kept(_model([(1000, 2000)], TSS=True, **PRIMED), _evidence(STEP))
    assert _kept(_model([(1000, 2000)], polyA=True, signal="AATAAA"), _evidence(STEP))  # not primed
    config(SE_model_primed_end_requires_TSS=False)
    assert _kept(_model([(1000, 2000)], **PRIMED), _evidence(STEP))


def test_a_primed_end_over_an_annotated_exon_needs_no_called_start(config):
    spliced = _model([(100, 300), (1900, 2600)])
    intronic = _model([(100, 300), (3000, 3300)])
    antisense = Transcript("chr1", [[1000, 2000]], "-")
    m = _model([(1000, 2000)], **PRIMED)
    assert _kept(m, _annotated(STEP, intronic, spliced))
    assert not _kept(m, _annotated(STEP, intronic, antisense))
    assert not _kept(m, _annotated(FLAT, spliced))  # the reads must still end there
    assert _kept(_model([(1000, 2000)], TSS=True, **PRIMED), _annotated(STEP, intronic))
    early = lambda e: R.filter_before_combining([m], [], [], e)
    assert early(_annotated(STEP, intronic, spliced)) == [m]
    assert early(_annotated(STEP, intronic)) == early(_evidence(STEP)) == []
    config(SE_model_annotated_exon_spares_primed_end=False)
    assert not _kept(m, _annotated(STEP, spliced))


def test_overlap_with_annotated_exons_matches_a_plain_scan():
    rng = random.Random(3)
    exons = [(a, a + rng.randint(0, 400)) for a in (rng.randint(1, 20000) for _ in range(60))]
    e = _annotated(FLAT, *(_model([x]) for x in exons))
    for a in (rng.randint(1, 20500) for _ in range(500)):
        b = a + rng.randint(0, 150)
        assert e.on_annotated_exon(a, b) == any(x <= b and y >= a for x, y in exons)


def test_spliced_models_and_annotated_overlaps_pass_the_early_filter():
    bad = _model([(1000, 2000)])
    reference = _model([(1200, 2000)])
    assert R.filter_before_combining([bad], [], [], _evidence(FLAT)) == []
    assert R.filter_before_combining([bad], [], [reference], _evidence(FLAT)) == [bad]
    spliced = _model([(100, 300), (900, 1500)])
    assert R.filter_by_end_evidence([spliced], _evidence(FLAT)) == [spliced]


def test_merging_is_untouched(monkeypatch):
    monkeypatch.setattr(LRAA_Globals, "LRAA_MODE", "MERGE")
    m = _model([(1000, 2000)])
    assert R.filter_by_end_evidence([m], _evidence(FLAT)) == [m]
    R.trim_open_end(m, [(1000, 1100)])
    assert tuple(m.get_coords()) == (1000, 2000)


def test_a_called_start_is_end_evidence_and_survives_a_primed_3prime_end():
    seq = "C" * 2000 + "A" * 20 + "C" * 500
    start, neither = _model([(1000, 2000)], TSS=True), _model([(1000, 2000)])
    evidence = TranscriptFiltering.filter_monoexonic_isoforms_by_terminal_evidence
    assert evidence([start, neither]) == [start]
    kept = TranscriptFiltering.filter_internally_primed_transcripts(
        [start, neither], seq, "+", None, restrict_filter_to_monoexonic=True
    )
    assert kept == [start]
    assert start.get_likely_internal_primed() is True


# --------------------------------------------------------------- the open end


def test_the_open_end_is_cut_where_the_reads_run_out():
    spans = [(1000, 1500)] * 99 + [(1000, 4000)]
    from_start = _model([(1000, 4000)], TSS=True)
    R.trim_open_end(from_start, spans)
    assert tuple(from_start.get_coords()) == (1000, 1500)
    both = _model([(1000, 4000)], TSS=True, polyA=True)
    R.trim_open_end(both, spans)
    assert tuple(both.get_coords()) == (1000, 4000)
    to_end = _model([(1000, 4000)], polyA=True)
    R.trim_open_end(to_end, [(3500, 4000)] * 99 + [(1000, 4000)])
    assert tuple(to_end.get_coords()) == (3500, 4000)


def test_an_annotated_start_wins_when_one_read_runs_from_it_to_the_site():
    span, ends = [(1000, 4000)], [(3900, 4000)] * 98 + [(2000, 4010)] * 8 + [(1530, 4000)]
    t = _model(span, polyA=True)
    for annotated, start in (((), 2000), ((1500,), 1500), ((1400,), 2000), ((1400, 1600), 1600), ((2500,), 2000)):
        t.annotated_5prime_ends = annotated
        assert R.longest_read_start(t, ends) == start
        # a long read that stops short of the site does not carry the annotated start to it
        assert R.longest_read_start(t, ends[:-1] + [(1000, 3000)]) == 2000
    t.annotated_5prime_ends = (1500,)
    R.trim_open_end(t, ends)
    assert tuple(t.get_coords()) == (1500, 4000)
    minus = _model(span, polyA=True)
    minus._orient = "-"
    minus.annotated_5prime_ends = (3500,)
    assert R.longest_read_start(minus, [(5000 - b, 5000 - a) for a, b in ends]) == 3500
    # only reference transcripts ending at the model's site
    assert R.annotated_starts(t, {(1200, 4050), (1100, 4051), (900, 3950)}) == (900, 1200)
    assert R.annotated_starts(minus, {(4800, 990), (4900, 900)}) == (4800,)
    assert R.annotated_starts(_model([(1000, 2000), (3000, 4000)]), {(1000, 4000)}) == ()


def test_a_start_not_called_is_that_of_the_longest_read_to_the_site(config, monkeypatch):
    span = [(1000, 4000)]
    # 98 fragments at the site, two reads reaching 2000, and one far longer stray
    ends = [(3900, 4000)] * 98 + [(2000, 4010)] * 8 + [(1000, 4000)]
    # overlapping fragments that stop short of the site cannot extend the model
    tiles = [(1000, 2100)] * 50
    assert R.longest_read_start(_model(span, polyA=True), ends + tiles) == 2000
    t = _model(span, polyA=True)
    R.trim_open_end(t, ends + tiles)
    assert tuple(t.get_coords()) == (2000, 4000)
    minus = _model(span, polyA=True)
    minus._orient = "-"
    assert R.longest_read_start(minus, [(5000 - b, 5000 - a) for a, b in ends + tiles]) == 3000
    config(SE_model_trim_min_depth_frac=None)
    assert R.longest_read_start(_model(span, polyA=True), ends) == 1000
    assert R.longest_read_start(_model(span, polyA=True), tiles) is None
    assert R.longest_read_start(_model(span, TSS=True, polyA=True), ends) is None
    assert R.longest_read_start(_model(span), ends) is None
    assert R.longest_read_start(_model([(1000, 2000), (3000, 4000)], polyA=True), ends) is None
    config(SE_model_open_start_from_longest_read=False)
    assert R.longest_read_start(_model(span, polyA=True), ends) is None
    config(SE_model_open_start_from_longest_read=True)
    monkeypatch.setattr(LRAA_Globals, "LRAA_MODE", "MERGE")
    assert R.longest_read_start(_model(span, polyA=True), ends) is None


def test_shape_filters_skip_models_with_both_ends():
    assert R.spared_shape_filters(_model([(1000, 4000)], TSS=True, polyA=True))
    assert not R.spared_shape_filters(_model([(1000, 4000)], TSS=True))


# --------------------------------------------------------------- the paths


def test_only_paths_with_a_called_end_build_isoforms(config):
    class MP:
        def __init__(self, path, names=("r",)):
            self.path, self.names = path, names

        def get_simple_path(self):
            return self.path

        def get_read_names(self):
            return self.names

    class Pair:
        def __init__(self, *a):
            self.mp = MP(*a)

        def get_multipath_and_count(self):
            return self.mp, 1

    class Counter:
        pass

    def left(sg):
        c = Counter()
        c._multipath_counter = {
            "tss": Pair(["TSS:1", "E:1"]), "polyA": Pair(["E:1", "POLYA:3"]),
            "none": Pair(["E:1", "E:2"]), "ref": Pair(["E:1"], ("reftranscript:x",)),
        }
        R.drop_unanchored_paths(c, sg)
        return set(c._multipath_counter)

    assert left(_Graph()) == {"tss", "polyA", "ref"}
    spliced = _Graph()
    spliced._restrict_splice_type = "ME"
    assert len(left(spliced)) == 4


def test_reads_sharing_a_polyA_site_do_not_tile_the_model(config):
    names = {f"r{i}": (3900, 4000) for i in range(50)}
    names["long"] = (1000, 4000)
    kept = lambda t: TranscriptFiltering.filter_monoexonic_isoforms_by_adjusted_TPM_ratio(
        [t], names, 0.2
    )

    def model(**kw):
        t = _model([(1000, 4000)], **kw)
        reads = type("Reads", (), {"get_read_names": lambda self: list(names)})()
        t.get_multipaths_evidence_assigned = lambda: [reads]
        return t

    assert kept(model(polyA=True))
    assert not kept(model())
    config(SE_model_open_start_from_longest_read=False)
    assert not kept(model(polyA=True))
