#!/usr/bin/env python3
"""Copy a bam without the reads' cap signal: a 5' soft clip that touches the alignment with G's
(C's at the right end of a minus-strand read) is cut from the read. usage: strip_cap.py in out"""

import sys

import pysam

n = 0
with pysam.AlignmentFile(sys.argv[1]) as src, pysam.AlignmentFile(
    sys.argv[2], "wb", header=src.header
) as out:
    for read in src:
        cigar = read.cigartuples
        minus = read.is_reverse
        op, clip = cigar[-1 if minus else 0]
        seq = read.query_sequence
        if op == 4 and (seq[-clip] == "C" if minus else seq[clip - 1] == "G"):
            read.query_sequence = seq[:-clip] if minus else seq[clip:]  # clears the qualities
            read.cigartuples = cigar[:-1] if minus else cigar[1:]
            n += 1
        out.write(read)
pysam.index(sys.argv[2])
print(f"stripped the cap signal of {n} reads")
sys.exit(0 if n else "FAIL: no read carried a cap signal")
