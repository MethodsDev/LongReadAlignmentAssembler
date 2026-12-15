"""JunctionQuality: per-read junction cleanliness and the locus support ratio."""

import os
import random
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


def _brute_force_ratios(introns):
    out = {}
    for lend, rend, support in introns:
        top = max(s for l2, r2, s in introns if l2 <= rend and r2 >= lend)
        out[(lend, rend)] = support / top if top > 0 else 1.0
    return out


def test_locus_support_ratios_match_brute_force():
    rng = random.Random(7)
    for _ in range(200):
        n = rng.randint(1, 40)
        coords = set()
        while len(coords) < n:
            lend = rng.randint(1, 500)
            coords.add((lend, lend + rng.randint(10, 300)))
        introns = [(l, r, rng.choice([0, 1, 2, 3, 5, 10, 50, 100])) for l, r in coords]
        assert JunctionQuality.locus_support_ratios(introns) == _brute_force_ratios(introns)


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
