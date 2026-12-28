"""Cell-type aware TSS / PolyA site pruning and nearest-peak site grouping.

The positions below are AIF1 (PBMC) read starts in miniature: a peak at 100 with its
shoulder 3-13 bp downstream, and a slightly taller peak at 152, 52 bp away.
"""

import os
import sys
from collections import Counter

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import LRAA_Globals  # noqa: E402
import SiteClusters  # noqa: E402
from GenomeFeature import TSS  # noqa: E402
from Splice_graph import aggregate_sites_within_window  # noqa: E402

STARTS = Counter({100: 434, 103: 92, 108: 145, 110: 160, 113: 67, 145: 117, 149: 87, 152: 469, 155: 36})


def _by_pos(sites):
    return {s[0]: s for s in sites}


def test_greedy_grouping_lets_the_first_peak_take_the_neighbours_shoulder():
    sites = _by_pos(aggregate_sites_within_window(STARTS, 50, 5, return_members=True, nearest_peak=False))
    assert sites[152][1] == 1173
    assert sites[100][1] == 434
    assert sites[100][2] == [100]


def test_nearest_peak_grouping_gives_each_start_to_the_closer_peak():
    sites = _by_pos(aggregate_sites_within_window(STARTS, 50, 5, return_members=True, nearest_peak=True))
    assert sites[100][2] == [100, 103, 108, 110, 113]
    assert sites[152][2] == [145, 149, 152, 155]
    assert sites[100][1] + sites[152][1] == sum(STARTS.values())


def test_peaks_are_the_same_either_way_and_default_follows_config():
    a = sorted(p for p, _ in aggregate_sites_within_window(STARTS, 50, 5, nearest_peak=False))
    b = sorted(p for p, _ in aggregate_sites_within_window(STARTS, 50, 5, nearest_peak=True))
    assert a == b
    saved = LRAA_Globals.config.get("site_grouping_nearest_peak")
    try:
        LRAA_Globals.config["site_grouping_nearest_peak"] = True
        assert _by_pos(aggregate_sites_within_window(STARTS, 50, 5))[100][1] == 898
    finally:
        LRAA_Globals.config["site_grouping_nearest_peak"] = saved


def test_cluster_support_sums_member_positions():
    counter = {"7": {100: 40.0, 103: 10.0, 152: 5.0}, "1": {152: 300.0}}
    assert SiteClusters.cluster_support_of([100, 103], counter) == {"7": 50.0}
    assert SiteClusters.cluster_support_of([152], counter) == {"7": 5.0, "1": 300.0}


def _site(pos, count, clusters):
    t = TSS("chr6", pos, pos, "+", count)
    t.cluster_support = clusters
    return t


def test_a_site_minor_overall_but_major_in_one_cluster_is_kept_by_that_cluster():
    main = _site(10, 20000, {"1": 9500.0, "7": 100.0})
    minor = _site(990, 545, {"1": 10.0, "7": 180.0})
    other = _site(1040, 1700, {"1": 130.0, "7": 5.0})
    sites = [main, minor, other]
    assert SiteClusters.kept_by_clusters(minor, sites, 0.05, 5) == ["7"]
    assert SiteClusters.kept_by_clusters(other, sites, 0.05, 5) == []


def test_too_few_reads_in_the_cluster_keep_nothing():
    main = _site(10, 2000, {"3": 3.0})
    minor = _site(990, 40, {"3": 4.0})
    assert SiteClusters.kept_by_clusters(minor, [main, minor], 0.05, 5) == []


def test_load_barcode_clusters_skips_bare_and_named_headers(tmp_path):
    p = tmp_path / "c.tsv"
    p.write_text("x\nAAAC\t3\nAAAG\t0\n")
    assert SiteClusters.load_barcode_clusters(str(p)) == {"AAAC": "3", "AAAG": "0"}
    p.write_text("cell_barcode\tcluster\nAAAC\tT_cells\n")
    assert SiteClusters.load_barcode_clusters(str(p)) == {"AAAC": "T_cells"}


def test_barcode_of_read_name():
    assert SiteClusters.barcode_of_read_name("GACATTGT^TTCG^molecule/4") == "GACATTGT"
    assert SiteClusters.barcode_of_read_name("molecule/4") is None


def test_mismatched_table_stops_the_run():
    import pytest

    with pytest.raises(RuntimeError):
        SiteClusters.check_match_rate(5000, 10, "chr6+")
    SiteClusters.check_match_rate(5000, 4000, "chr6+")
    SiteClusters.check_match_rate(500, 0, "chr6+")  # too few barcoded reads to judge


def test_a_ten_percent_share_on_few_reads_is_not_enough_but_on_many_is():
    # 6 of 20 reads (30%) could be chance against a 20% fraction at the default z;
    # 60 of 200 cannot (the remaining cells use the site at 1%)
    main = _site(10, 1000, {"5": 14.0, "2": 990.0})
    minor = _site(990, 50, {"5": 6.0, "2": 10.0})
    assert SiteClusters.kept_by_clusters(minor, [main, minor], 0.2, 5) == []
    main.cluster_support = {"5": 140.0, "2": 990.0}
    minor.cluster_support = {"5": 60.0, "2": 10.0}
    assert SiteClusters.kept_by_clusters(minor, [main, minor], 0.2, 5) == ["5"]


def test_a_site_with_the_same_share_in_every_cluster_is_not_cluster_specific():
    # 8% everywhere, but over many reads the bound clears 5% in each cluster:
    # without the comparison with the rest, every cluster would keep it
    main = _site(10, 10000, {"1": 4600.0, "2": 4600.0, "3": 4600.0})
    minor = _site(990, 1200, {"1": 400.0, "2": 400.0, "3": 400.0})
    assert SiteClusters.kept_by_clusters(minor, [main, minor], 0.05, 5) == []


def test_a_share_only_a_little_above_the_rest_is_not_enough():
    # 25% in cluster 1 vs 10% in the rest: confident, but under the 0.2 difference
    main = _site(10, 10000, {"1": 750.0, "2": 9000.0})
    minor = _site(990, 1250, {"1": 250.0, "2": 1000.0})
    assert SiteClusters.kept_by_clusters(minor, [main, minor], 0.05, 5) == []
    minor.cluster_support = {"1": 500.0, "2": 1000.0}  # 40% vs 10%
    assert SiteClusters.kept_by_clusters(minor, [main, minor], 0.05, 5) == ["1"]


def test_the_bound_uses_raw_reads_not_depth_weights():
    # weights (1/p >= 1) make 6 of 20 reads look like 60 of 200; the raw count decides
    main = _site(10, 1000, {"5": 140.0, "2": 990.0})
    minor = _site(990, 50, {"5": 60.0, "2": 10.0})
    assert SiteClusters.kept_by_clusters(minor, [main, minor], 0.2, 5) == ["5"]
    main.cluster_reads = {"5": 14.0, "2": 990.0}
    minor.cluster_reads = {"5": 6.0, "2": 10.0}
    assert SiteClusters.kept_by_clusters(minor, [main, minor], 0.2, 5) == []


def test_counter_keeps_weight_and_reads():
    c = SiteClusters.new_cluster_counter()
    for w in (2.5, 2.5, 1.0):
        v = c["3"][100]
        v[0] += w
        v[1] += 1
    t = TSS("chr6", 100, 100, "+", 6)
    SiteClusters.set_site_cluster_support(t, [100, 101], c)
    assert t.cluster_support == {"3": 6.0}
    assert t.cluster_reads == {"3": 3}


def test_wilson_lower_bound():
    assert SiteClusters.wilson_lower_bound(0, 0, 3.09) == 0.0
    assert SiteClusters.wilson_lower_bound(5, 10, 0) == 0.5
    lo = SiteClusters.wilson_lower_bound(50, 100, 1.96)
    assert 0.40 < lo < 0.41


# --- exact full-bam counts (SiteClusters.count_exact), the cell floor, downstream A ---


def _write_bam(path, reads, contig="chrT", length=3000):
    import pysam

    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": contig, "LN": length}]}
    with pysam.AlignmentFile(path, "wb", header=header) as out:
        for i, (start1, cigar, reverse, cb, seq) in enumerate(sorted(reads, key=lambda r: r[0])):
            a = pysam.AlignedSegment()
            a.query_name = f"r{i}"
            a.reference_id = 0
            a.reference_start = start1 - 1
            a.cigarstring = cigar
            a.query_sequence = seq
            a.query_qualities = pysam.qualitystring_to_array("I" * len(seq))
            a.mapping_quality = 60
            a.flag = 16 if reverse else 0
            a.set_tag("NM", 0)
            if cb is not None:
                a.set_tag("CB", cb)
                a.set_tag("XM", f"U{i}")
            out.write(a)
    pysam.index(path)


class _FakeGraph:
    def __init__(self, splice_type=None):
        self._contig_acc = "chrT"
        self._contig_strand = "+"
        self._restrict_splice_type = splice_type
        self._SE_read_encapsulation_mask = None


def _exact_setup(tmp_path, monkeypatch):
    bam = str(tmp_path / "full.bam")
    M50 = "A" * 50
    reads = [
        (100, "50M", False, "cellA", M50),
        (100, "50M", False, "cellA", M50),
        (101, "50M", False, "cellA", M50),
        (101, "50M", False, "cellB", M50),
        (100, "5S50M", False, "cellC", "CTCTC" + M50),  # 5' soft clip: not a TSS read
        (100, "50M", True, "cellA", M50),  # other strand
        (100, "50M", False, "cellZ", M50),  # barcode not in the table
        (102, "20M200N30M", False, "cellD", M50),  # spliced
        (500, "50M", False, "cellA", M50),
        (500, "50M", False, "cellA", M50),
    ]
    _write_bam(bam, reads)
    table = tmp_path / "clusters.tsv"
    table.write_text("cellA\t1\ncellB\t1\ncellC\t2\ncellD\t2\n")
    monkeypatch.setitem(LRAA_Globals.config, "site_cell_clusters_tsv", str(table))
    monkeypatch.setitem(LRAA_Globals.config, "min_mapping_quality", 0)
    monkeypatch.setitem(LRAA_Globals.config, "max_soft_clip_at_TSS", 0)
    monkeypatch.setitem(LRAA_Globals.config, "rdna_mask_intervals", None)
    monkeypatch.setitem(LRAA_Globals.config, "counted_genes_mask_intervals", None)
    monkeypatch.setattr(SiteClusters, "_full_bam", {"path": bam})
    a = TSS("chrT", 100, 100, "+", 4)
    a.cluster_span = (100, 102)
    b = TSS("chrT", 500, 500, "+", 2)
    b.cluster_span = (500, 500)
    return a, b


def test_exact_counts_take_reads_and_cells_from_the_full_bam(tmp_path, monkeypatch):
    a, b = _exact_setup(tmp_path, monkeypatch)
    assert SiteClusters.count_exact(_FakeGraph(), [a, b], "TSS")
    # cluster 1: 4 reads from cellA (3) and cellB (1); cluster 2: only the spliced read
    # (cellC's read is 5'-clipped; the reverse read and cellZ's do not count)
    assert a.cluster_exact == {"1": (4, 2), "2": (1, 1)}
    assert b.cluster_exact == {"1": (2, 1)}


def test_exact_counts_follow_the_graph_pass_splice_type(tmp_path, monkeypatch):
    a, b = _exact_setup(tmp_path, monkeypatch)
    SiteClusters.count_exact(_FakeGraph("ME"), [a, b], "TSS")
    assert a.cluster_exact == {"2": (1, 1)}
    assert b.cluster_exact == {}
    SiteClusters.count_exact(_FakeGraph("SE"), [a, b], "TSS")
    assert a.cluster_exact == {"1": (4, 2)}


def test_no_full_bam_means_no_exact_counts(monkeypatch):
    monkeypatch.setattr(SiteClusters, "_full_bam", {"path": None})
    a = TSS("chrT", 100, 100, "+", 4)
    assert not SiteClusters.count_exact(_FakeGraph(), [a], "TSS")
    assert getattr(a, "cluster_exact", None) is None


def test_exact_counts_need_enough_cells(monkeypatch):
    major = TSS("chrT", 1000, 1000, "+", 1000)
    minor = TSS("chrT", 2000, 2000, "+", 30)
    major.cluster_exact = {"1": (40, 30), "2": (500, 200)}
    minor.cluster_exact = {"1": (60, 3), "2": (5, 5)}  # 60 reads, but from 3 cells
    monkeypatch.setitem(LRAA_Globals.config, "site_cell_clusters_min_cells", 5)
    assert SiteClusters.kept_by_clusters(minor, [major, minor], 0.05, 5, z=3.09) == []
    minor.cluster_exact = {"1": (60, 12), "2": (5, 5)}
    assert SiteClusters.kept_by_clusters(minor, [major, minor], 0.05, 5, z=3.09) == ["1"]


def test_with_no_other_clustered_cells_nothing_is_cluster_specific(monkeypatch):
    major = TSS("chrT", 1000, 1000, "+", 1000)
    minor = TSS("chrT", 2000, 2000, "+", 30)
    major.cluster_exact = {"1": (40, 30)}
    minor.cluster_exact = {"1": (60, 12)}
    assert SiteClusters.kept_by_clusters(minor, [major, minor], 0.05, 5, z=3.09) == []


def test_downstream_A_count_both_strands():
    import Util_funcs

    #         1234567890123456789012345
    seq = "CCCCCGAAAAAAACCCCCTTTTTTGGG"
    # '+': the 10 bases after position 6 (G) are AAAAAAACCC
    assert Util_funcs.downstream_A_count(seq, 6, "+") == 7
    # '-': the 10 bases before position 25 (G) are CCCTTTTTTG... reading 15-24
    assert Util_funcs.downstream_A_count(seq, 25, "-") == 6


# --- isoform reprieve helpers ---


class _MP:
    def __init__(self, ids):
        self._ids = set(ids)

    def get_read_ids(self):
        return set(self._ids)


class _Names:
    def __init__(self, d):
        self.d = d

    def get_name(self, rid):
        return self.d.get(rid)


def _iso_setup(monkeypatch, n_major=900, n_minor_c1=40, n_minor_cells=40):
    names, weights = {}, {}
    rid = 0
    major, minor = [], []
    # the major isoform: reads spread over clusters 1 and 2, half of them weighted 2
    for i in range(n_major):
        rid += 1
        names[rid] = f"cell{i % 300}^u^r{rid}"
        weights[rid] = 2.0 if i % 2 else 1.0
        major.append(rid)
    # the minor isoform: only in cluster 1 cells
    for i in range(n_minor_c1):
        rid += 1
        names[rid] = f"cell{i % n_minor_cells}^u^r{rid}"
        weights[rid] = 1.0
        minor.append(rid)
    clusters = {f"cell{i}": ("1" if i < 100 else "2") for i in range(300)}
    monkeypatch.setattr(LRAA_Globals, "READ_NAME_STORE", _Names(names))
    monkeypatch.setattr(LRAA_Globals, "READ_WEIGHT_REGISTRY", weights)
    mp_major, mp_minor = _MP(major), _MP(minor)
    fra = {"major": {mp_major: 1.0}, "minor": {mp_minor: 1.0}}
    n_compat = {mp_major: 1, mp_minor: 1}
    return fra, n_compat, clusters


def test_isoform_reprieve_keeps_a_model_concentrated_in_one_cluster(monkeypatch):
    fra, n_compat, clusters = _iso_setup(monkeypatch)
    cache = {}
    tot = SiteClusters.gene_cluster_totals(fra, clusters, cache)
    own = SiteClusters.isoform_unique_cluster_support("minor", fra, n_compat, clusters, cache)
    assert own["1"][0] == 40 and own["1"][2] == 40
    pooled = 40 / (40 + 1350)  # weighted pooled share, ~2.9%
    assert SiteClusters.isoform_kept_by_clusters(own, tot, pooled, 0.01) == ["1"]


def test_isoform_reprieve_needs_cells_and_enrichment(monkeypatch):
    fra, n_compat, clusters = _iso_setup(monkeypatch, n_minor_cells=3)
    cache = {}
    tot = SiteClusters.gene_cluster_totals(fra, clusters, cache)
    own = SiteClusters.isoform_unique_cluster_support("minor", fra, n_compat, clusters, cache)
    assert own["1"][2] == 3
    assert SiteClusters.isoform_kept_by_clusters(own, tot, 0.029, 0.01) == []  # 3 cells
    fra, n_compat, clusters = _iso_setup(monkeypatch)
    cache = {}
    tot = SiteClusters.gene_cluster_totals(fra, clusters, cache)
    own = SiteClusters.isoform_unique_cluster_support("minor", fra, n_compat, clusters, cache)
    # a pooled share so high that the cluster share is not 2x it
    assert SiteClusters.isoform_kept_by_clusters(own, tot, 0.06, 0.01) == []


def test_isoform_reprieve_ignores_shared_reads(monkeypatch):
    fra, n_compat, clusters = _iso_setup(monkeypatch)
    mp_minor = next(iter(fra["minor"]))
    n_compat[mp_minor] = 2  # assignable to another isoform too: not unique
    own = SiteClusters.isoform_unique_cluster_support("minor", fra, n_compat, clusters, {})
    assert own == {}


def test_isoform_reprieve_must_separate_from_the_remaining_cells(monkeypatch):
    """2x enriched and above the pooled minimum in the cluster is not enough when the
    share there and in the remaining cells could be the same."""
    monkeypatch.setitem(LRAA_Globals.config, "site_cell_clusters_min_confidence_z", 3.09)
    key = "isoform_cell_clusters_require_above_rest"
    # cluster 1: 8 of 40 reads; the rest: 10 of 200 (pooled 7.5%)
    own = {"1": (8, 8.0, 8), "2": (10, 10.0, 10)}
    tot = {"1": [40, 40.0, 40.0], "2": [200, 200.0, 200.0]}
    monkeypatch.setitem(LRAA_Globals.config, key, False)
    assert SiteClusters.isoform_kept_by_clusters(own, tot, 0.075, 0.01) == ["1"]
    monkeypatch.setitem(LRAA_Globals.config, key, True)
    assert SiteClusters.isoform_kept_by_clusters(own, tot, 0.075, 0.01) == []
    # the same shares on ten times the reads separate
    own = {"1": (80, 80.0, 80), "2": (100, 100.0, 100)}
    tot = {"1": [400, 400.0, 400.0], "2": [2000, 2000.0, 2000.0]}
    assert SiteClusters.isoform_kept_by_clusters(own, tot, 0.075, 0.01) == ["1"]
    # ten times the weight on the same reads is not ten times the evidence
    own = {"1": (8, 80.0, 8), "2": (10, 100.0, 10)}
    tot = {"1": [40, 400.0, 4000.0], "2": [200, 2000.0, 20000.0]}
    assert SiteClusters.isoform_kept_by_clusters(own, tot, 0.075, 0.01) == []
    # nothing to compare with
    assert SiteClusters.isoform_kept_by_clusters(
        {"1": (80, 80.0, 80)}, {"1": [400, 400.0, 400.0]}, 0.075, 0.01) == []
