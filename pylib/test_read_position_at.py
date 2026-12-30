"""read_position_at must answer as a lookup in get_aligned_pairs does."""

import os
import random
import sys

import pysam

sys.path.insert(0, os.path.dirname(os.path.realpath(__file__)))

from Pretty_alignment import read_position_at


def _read(cigar):
    a = pysam.AlignedSegment()
    a.query_name = "r"
    a.reference_start = 99
    a.cigartuples = cigar
    a.query_sequence = "A" * sum(n for op, n in cigar if op in (0, 1, 4, 7, 8))
    return a


def test_same_answer_as_aligned_pairs():
    rng = random.Random(1)
    cigars = [
        [(0, 20)],
        [(4, 5), (0, 10), (3, 100), (0, 12), (4, 7)],
        [(5, 3), (4, 2), (7, 4), (8, 1), (7, 6), (5, 9)],
        [(0, 5), (1, 3), (0, 5), (2, 4), (0, 6)],
    ]
    for _ in range(200):
        ops = [(0, rng.randint(1, 9))]
        for _ in range(rng.randint(0, 6)):
            ops += [(rng.choice((1, 2, 3)), rng.randint(1, 9)), (rng.choice((0, 7, 8)), rng.randint(1, 9))]
        cigars.append([(4, rng.randint(1, 6))] + ops + [(4, rng.randint(1, 6))])
    for cigar in cigars:
        read = _read(cigar)
        pairs = {y + 1: x + 1 for x, y in read.get_aligned_pairs(matches_only=True)}
        for pos in range(95, read.reference_end + 5):
            assert read_position_at(read, pos) == pairs.get(pos), (cigar, pos)
