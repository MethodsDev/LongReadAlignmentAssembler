"""Cell-type aware TSS / PolyA site pruning and nearest-peak site grouping.

The positions below are AIF1 (PBMC) read starts in miniature: a peak at 100 with its
shoulder 3-13 bp downstream, and a slightly taller peak at 152, 52 bp away.
"""

import os
import sys
from collections import Counter

import pytest

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import LRAA_Globals  # noqa: E402
import SiteClusters  # noqa: E402
from GenomeFeature import PolyAsite, TSS  # noqa: E402
from Splice_graph import aggregate_sites_within_window  # noqa: E402
from Transcript import Transcript  # noqa: E402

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


def _count_one_site_at_a_time(splice_graph, sites, kind):
    """The definition count_exact must reproduce, without its shared pass over the bam:
    each site alone sees only its own reads."""
    out = []
    for site in sites:
        alone = TSS(*site.args) if kind == "TSS" else PolyAsite(*site.args)
        alone.cluster_span = site.cluster_span
        SiteClusters.count_exact(splice_graph, [alone], kind)
        out.append(alone.cluster_exact)
    return out


@pytest.mark.parametrize("splice_type", [None, "ME", "SE"])
@pytest.mark.parametrize("kind", ["TSS", "PolyA"])
@pytest.mark.parametrize("masked", [False, True])
def test_counting_sites_together_equals_counting_them_one_by_one(
    tmp_path, monkeypatch, splice_type, kind, masked
):
    """Near, overlapping and far-apart site spans, spliced and unspliced reads, clips,
    reads outside the clusters, and an SE mask with a weak junction."""
    import random

    rng = random.Random(5)
    bam = str(tmp_path / "many.bam")
    reads = []
    for _ in range(1500):
        start = rng.choice([500, 512, 530, 700, 9000]) + rng.randint(-12, 12)
        left = rng.randint(30, 60)
        clip = rng.choice([0, 0, 0, 4])
        right = rng.randint(30, 60)
        if rng.random() < 0.3:
            cigar, n = "%dM100N%dM" % (left, right), left + right
        elif rng.random() < 0.2:
            cigar, n = "%dM3D%dM" % (left, right), left + right  # a small gap, joined
        else:
            cigar, n = "%dM" % (left + right), left + right
        if clip:
            cigar = "%dS%s%dS" % (clip, cigar, clip)
        cb = rng.choice(["cellA", "cellB", "cellC", "cellZ", None])
        reads.append((start, cigar, rng.random() < 0.1, cb, "C" * (n + 2 * clip)))
    _write_bam(bam, reads, length=20000)
    monkeypatch.setattr(SiteClusters, "_full_bam", {"path": bam})
    monkeypatch.setitem(LRAA_Globals.config, "min_mapping_quality", 0)
    monkeypatch.setitem(LRAA_Globals.config, "rdna_mask_intervals", None)
    monkeypatch.setitem(LRAA_Globals.config, "counted_genes_mask_intervals", None)
    monkeypatch.setattr(
        SiteClusters, "get_barcode_clusters", lambda: {"cellA": "1", "cellB": "2", "cellC": "1"}
    )
    graph = _FakeGraph(splice_type)
    if masked:
        t = Transcript("chrT", [[480, 540], [641, 720]], "+")
        t.get_intron_read_support = lambda: {(541, 640): 1}
        graph._SE_read_encapsulation_mask = [t]

    def make(lend, rend):
        args = ("chrT", (lend + rend) // 2, (lend + rend) // 2, "+", 9)
        site = TSS(*args) if kind == "TSS" else PolyAsite(*args)
        site.args = args
        site.cluster_span = (lend, rend)
        return site

    if kind == "TSS":
        spans = [(495, 505), (505, 520), (521, 540), (690, 710), (8990, 9010)]
    else:
        spans = [(560, 580), (575, 610), (611, 640), (700, 760), (9060, 9100)]
    sites = [make(*s) for s in spans]
    assert SiteClusters.count_exact(graph, sites, kind)
    together = [s.cluster_exact for s in sites]
    assert together == _count_one_site_at_a_time(graph, sites, kind)
    if not masked:
        assert sum(n for c in together for n, _ in c.values()) > 50
