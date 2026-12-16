"""JunctionQuality: per-read junction cleanliness and the locus support ratio."""

import os
import random

import pytest
import sys

import pysam

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import JunctionQuality

# 0-based: exon1 = [0, 20), intron = [20, 40), exon2 = [40, 60)
GENOME = "ACGTACGTACGTACGTACGT" + "GT" + "A" * 16 + "AG" + "TTGCATTGCAGGCATTGCAA"


def _read(cigar, query, ref_start=0):
    header = pysam.AlignmentHeader.from_dict({"SQ": [{"SN": "c", "LN": len(GENOME)}]})
    r = pysam.AlignedSegment(header)
    r.query_name = "r"
    r.reference_id = 0
    r.reference_start = ref_start
    r.cigarstring = cigar
    r.query_sequence = query
    return r


def _spliced(exon1, exon2):
    return exon1 + exon2


def test_perfect_read_is_clean():
    q = _spliced(GENOME[0:20], GENOME[40:60])
    out = list(JunctionQuality.read_junction_cleanliness(_read("20M20N20M", q), GENOME, 5))
    # 1-based inclusive intron coordinates
    assert out == [(21, 40, True)]


def test_mismatch_inside_window_is_dirty():
    q = list(_spliced(GENOME[0:20], GENOME[40:60]))
    q[17] = "A" if q[17] != "A" else "C"  # 3 nt before the donor
    out = list(JunctionQuality.read_junction_cleanliness(_read("20M20N20M", "".join(q)), GENOME, 5))
    assert out == [(21, 40, False)]


def test_mismatch_outside_window_is_clean():
    q = list(_spliced(GENOME[0:20], GENOME[40:60]))
    q[10] = "A" if q[10] != "A" else "C"  # 10 nt before the donor, window 5
    q[30] = "A" if q[30] != "A" else "C"  # 10 nt after the acceptor
    out = list(JunctionQuality.read_junction_cleanliness(_read("20M20N20M", "".join(q)), GENOME, 5))
    assert out == [(21, 40, True)]


def test_N_base_is_not_a_mismatch():
    q = list(_spliced(GENOME[0:20], GENOME[40:60]))
    q[19] = "N"
    out = list(JunctionQuality.read_junction_cleanliness(_read("20M20N20M", "".join(q)), GENOME, 5))
    assert out == [(21, 40, True)]


def test_indels_near_junction_are_dirty():
    # deletion of ref base 42 (2 nt after the acceptor)
    q = GENOME[0:20] + GENOME[40:42] + GENOME[43:60]
    out = list(JunctionQuality.read_junction_cleanliness(_read("20M20N2M1D17M", q), GENOME, 5))
    assert out == [(21, 40, False)]
    # insertion after ref base 17 (upstream window)
    q = GENOME[0:18] + "G" + GENOME[18:20] + GENOME[40:60]
    out = list(JunctionQuality.read_junction_cleanliness(_read("18M1I2M20N20M", q), GENOME, 5))
    assert out == [(21, 40, False)]
    # the same insertion far from the junction
    q = GENOME[0:5] + "G" + GENOME[5:20] + GENOME[40:60]
    out = list(JunctionQuality.read_junction_cleanliness(_read("5M1I15M20N20M", q), GENOME, 5))
    assert out == [(21, 40, True)]


def test_soft_clip_is_not_an_error():
    q = "TTT" + _spliced(GENOME[17:20], GENOME[40:60])
    out = list(JunctionQuality.read_junction_cleanliness(_read("3S3M20N20M", q, ref_start=17), GENOME, 5))
    assert out == [(21, 40, True)]


def _brute_force_ratios(introns, margin=0):
    """Competitors of i: every overlapping intron, minus (margin > 0) those containing i with
    more than margin to spare on both sides."""
    out = {}
    for lend, rend, support in introns:
        top = max(
            s
            for l2, r2, s in introns
            if l2 <= rend
            and r2 >= lend
            and not (margin > 0 and l2 < lend - margin and r2 > rend + margin)
        )
        out[(lend, rend)] = support / top if top > 0 else 1.0
    return out


@pytest.mark.parametrize("margin", [0, 20, 250, 1000])
def test_locus_support_ratios_match_brute_force(margin):
    rng = random.Random(7 + margin)
    for _ in range(200):
        n = rng.randint(1, 40)
        coords = set()
        while len(coords) < n:
            lend = rng.randint(1, 3000)
            coords.add((lend, lend + rng.randint(10, rng.choice([300, 3000]))))
        # shared splice sites, nested and shifted introns
        for l, r in list(coords)[: n // 3]:
            coords.add((l, r + rng.randint(1, 600)))
            coords.add((l - rng.randint(1, 600), r))
            coords.add((l - rng.randint(1, 30), r + rng.randint(1, 30)))
            coords.add((l - rng.randint(200, 1500), r + rng.randint(200, 1500)))
        coords = {(l, r) for l, r in coords if l >= 1}
        introns = [(l, r, rng.choice([0, 1, 2, 3, 5, 10, 50, 100])) for l, r in coords]
        got = JunctionQuality.locus_support_ratios(introns, container_margin=margin)
        assert got == _brute_force_ratios(introns, margin)


def _ratio(introns, cand, margin):
    return JunctionQuality.locus_support_ratios(introns, container_margin=margin)[cand]


def test_nested_gene_intron_kept_at_250_pruned_at_0():
    # BT474 chr19: ENSG00000269688 intron (4 reads) nested in HNRNPL's intron (326 reads),
    # whose ends are 830 and 437 nt away
    introns = [(38844105, 38845649, 326), (38844935, 38845212, 4)]
    assert _ratio(introns, (38844935, 38845212), 250) == 1.0
    assert _ratio(introns, (38844935, 38845212), 0) == 4 / 326
    # 437 nt is within a 500 nt margin: the host counts again
    assert _ratio(introns, (38844935, 38845212), 500) == 4 / 326


def test_both_ends_shifted_partial_overlap_still_minor():
    # an alignment slide of a strong junction, -17 / +18 nt: no shared site, not contained
    introns = [(11058, 11434, 2986), (11041, 11416, 9)]
    assert _ratio(introns, (11041, 11416), 250) == 9 / 2986


def test_weak_spanning_candidate_over_strong_intron_still_minor():
    # the candidate contains the strong intron, not the other way round
    introns = [(32388100, 32392239, 1581), (32387977, 32408226, 3)]
    assert _ratio(introns, (32387977, 32408226), 250) == 3 / 1581


def test_container_with_one_end_within_margin_counts():
    introns = [(1000, 5000, 400), (1200, 4800, 2)]  # right end 200 nt away, left 200 nt
    assert _ratio(introns, (1200, 4800), 250) == 2 / 400
    introns = [(100, 4900, 400), (1200, 4800, 2)]  # left 1100 nt away, right 100 nt
    assert _ratio(introns, (1200, 4800), 250) == 2 / 400
    introns = [(100, 6000, 400), (1200, 4800, 2)]  # both ends > 250 nt away
    assert _ratio(introns, (1200, 4800), 250) == 1.0


def test_container_sharing_a_site_counts():
    introns = [(100, 9000, 400), (100, 4800, 2)]
    assert _ratio(introns, (100, 4800), 250) == 2 / 400
    introns = [(100, 9000, 400), (5000, 9000, 2)]
    assert _ratio(introns, (5000, 9000), 250) == 2 / 400


def test_locus_support_ratio_long_spanning_intron():
    # a strong intron that starts long before many short ones still counts for them
    introns = [(10, 100000, 200)] + [(100 + 10 * i, 105 + 10 * i, 1) for i in range(5000)]
    ratios = JunctionQuality.locus_support_ratios(introns)
    assert ratios[(10, 100000)] == 1.0
    assert ratios[(100 + 10 * 4999, 105 + 10 * 4999)] == 1 / 200


def test_alignment_past_the_contig_end_does_not_fail():
    # downstream block runs 5 bases past the contig end
    short_genome = GENOME[:55]
    q = _spliced(GENOME[0:20], GENOME[40:60])
    out = list(JunctionQuality.read_junction_cleanliness(_read("20M20N20M", q), short_genome, 20))
    assert out == [(21, 40, True)]
