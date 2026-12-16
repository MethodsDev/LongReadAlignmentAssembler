"""Alignment quality of reads at splice junctions.

A read is *clean* at one of its junctions when its alignment carries no mismatched, inserted or
deleted base within `window` reference bases of either splice site: the last `window` aligned
reference bases of the exon block before the junction and the first `window` of the block after
it. Only those two blocks are examined, so the window stops at a neighbouring junction or at the
alignment end, and soft clips are not errors.

A junction whose reads are all dirty right at the splice sites is more likely an alignment
artifact than a real intron. Splice_graph uses the clean-read count of each intron to prune minor
introns (junction_clean_min_reads, junction_clean_window, junction_clean_max_locus_ratio).

The idea of judging a junction by its perfectly aligned reads is ESPRESSO's:
  Gao Y, et al. ESPRESSO: Robust discovery and quantification of transcript isoforms from
  error-prone long-read RNA-seq data. Sci Adv 2023;9:eabq5072. doi:10.1126/sciadv.abq5072
This module is an independent implementation written for LRAA; it uses no ESPRESSO code.
"""

import logging
from collections import defaultdict

import pysam

import Util_funcs

logger = logging.getLogger(__name__)

# pysam CIGAR operation codes
_MATCH_OPS = (0, 7, 8)  # M, =, X
_INS = 1
_DEL = 2
_REF_SKIP = 3  # N
_SOFT_CLIP = 4


def _exon_blocks(read):
    """Split the alignment at its N operations.

    Returns a list of blocks, one per aligned exon segment. Each block is a list of
    (op, ref_start, query_start, length) for the M/=/X, I and D operations it holds; ref_start
    is 0-based. An insertion's ref_start is the reference base that follows it.
    """
    blocks = [[]]
    ref_pos = read.reference_start
    query_pos = 0
    for op, length in read.cigartuples:
        if op in _MATCH_OPS or op == _INS or op == _DEL:
            blocks[-1].append((op, ref_pos, query_pos, length))
            if op != _INS:
                ref_pos += length
            if op != _DEL:
                query_pos += length
        elif op == _REF_SKIP:
            blocks.append([])
            ref_pos += length
        elif op == _SOFT_CLIP:
            query_pos += length
        # H and P consume neither the reference nor the stored query sequence
    return blocks


def _block_ref_span(block):
    """0-based [start, end) reference span of an exon block."""
    start = min(seg[1] for seg in block)
    end = max(seg[1] + (seg[3] if seg[0] != _INS else 0) for seg in block)
    return start, end


def _window_has_error(block, lo, hi, upstream, query_seq, contig_seq):
    """True if the block has a mismatch, insertion or deletion inside reference [lo, hi] (0-based, inclusive).

    An insertion sits between two reference bases. It falls in the upstream window when the base
    before it is inside, and in the downstream window when the base after it is inside.
    Mismatches against an N, in the read or the genome, are not errors, and bases an
    alignment places past the end of the contig sequence are not compared.
    """
    for op, ref_start, query_start, length in block:
        if op == _INS:
            anchor = ref_start - 1 if upstream else ref_start
            if lo <= anchor <= hi:
                return True
            continue
        a = max(ref_start, lo)
        b = min(ref_start + length - 1, hi)
        if a > b:
            continue
        if op == _DEL:
            return True
        for pos in range(a, min(b, len(contig_seq) - 1) + 1):
            genome_base = contig_seq[pos].upper()
            read_base = query_seq[query_start + (pos - ref_start)].upper()
            if genome_base != read_base and genome_base != "N" and read_base != "N":
                return True
    return False


def read_junction_cleanliness(read, contig_seq, window):
    """Yield (intron_lend, intron_rend, is_clean) for each junction (N operation) of the read.

    Intron coordinates are 1-based and inclusive, as in Splice_graph. contig_seq is the whole
    contig, 0-based.
    """
    query_seq = read.query_sequence
    if query_seq is None:
        return
    blocks = _exon_blocks(read)
    for upstream_block, downstream_block in zip(blocks, blocks[1:]):
        if not upstream_block or not downstream_block:
            continue
        up_start, up_end = _block_ref_span(upstream_block)
        dn_start, dn_end = _block_ref_span(downstream_block)
        dirty = _window_has_error(
            upstream_block, max(up_start, up_end - window), up_end - 1, True, query_seq, contig_seq
        ) or _window_has_error(
            downstream_block, dn_start, min(dn_end, dn_start + window) - 1, False, query_seq, contig_seq
        )
        # up_end (0-based, exclusive) is the first intron base 0-based; dn_start (0-based) is
        # the last intron base 1-based.
        yield (up_end + 1, dn_start, not dirty)


def count_clean_reads_per_intron(
    bam_files, contig_acc, contig_strand, contig_seq, window, region_lend=None, region_rend=None
):
    """{(intron_lend, intron_rend): number of reads clean at that junction}.

    Counts over the alignments LRAA keeps for this contig strand (Util_funcs.quant_discard_reason).
    """
    counts = defaultdict(int)
    for bam_file in bam_files:
        with pysam.AlignmentFile(bam_file, "rb") as bam:
            if region_lend is not None and region_rend is not None:
                reads = bam.fetch(contig_acc, max(0, region_lend - 1), region_rend)
            else:
                reads = bam.fetch(contig_acc)
            for read in reads:
                if Util_funcs.quant_discard_reason(read, contig_strand) is not None:
                    continue
                if not any(op == _REF_SKIP for op, _ in read.cigartuples):
                    continue
                for lend, rend, clean in read_junction_cleanliness(read, contig_seq, window):
                    if clean:
                        counts[(lend, rend)] += 1
    logger.info(
        "[{}{}] junction quality: clean reads (window {} nt) counted for {} introns".format(
            contig_acc, contig_strand, window, len(counts)
        )
    )
    return counts


def locus_support_ratios(introns, container_margin=0):
    """Each intron's read support over the highest support among its locus competitors.

    introns: iterable of (lend, rend, support). Returns {(lend, rend): ratio}, with ratio 1.0
    where the top support is 0.

    The competitors of intron i are the introns j overlapping it (lend_j <= rend_i and
    rend_j >= lend_i), i itself included, so ratios are <= 1. With container_margin D > 0, an
    intron that spans i with room to spare on both sides -- lend_j < lend_i - D and
    rend_j > rend_i + D, so it contains i and shares neither splice site -- is not a competitor:
    a host-gene intron over a nested gene, say. A container with an end within D of i's, or
    sharing a splice site, still is, and so is every partial overlap.

    D = 0: the top support is taken in two parts, introns starting inside [lend_i, rend_i] (a
    range maximum over introns sorted by start) and introns starting before lend_i that reach it
    (a sweep in start order). D > 0: the introns starting before lend_i that compete are those
    starting in [lend_i - D, lend_i) that reach lend_i, and those ending in [lend_i, rend_i + D];
    each is a two-sided range maximum, answered offline with a max segment tree.
    """
    import bisect
    import heapq

    items = sorted(introns, key=lambda x: (x[0], x[1]))
    n = len(items)
    if n == 0:
        return {}
    starts = [x[0] for x in items]
    supports = [x[2] for x in items]

    # sparse table for range maxima over supports
    table = [supports]
    span = 1
    while 2 * span <= n:
        prev = table[-1]
        table.append([max(prev[i], prev[i + span]) for i in range(n - 2 * span + 1)])
        span *= 2

    def range_max(i, j):  # inclusive indices, i <= j
        level = (j - i + 1).bit_length() - 1
        return max(table[level][i], table[level][j - (1 << level) + 1])

    # part 1, every D: introns starting inside [lend_i, rend_i] (all overlap i; none spans it)
    top = []
    for lend, rend, support in items:
        first = bisect.bisect_left(starts, lend)
        last = bisect.bisect_right(starts, rend) - 1
        top.append(range_max(first, last))

    if container_margin <= 0:
        # part 2: introns starting before lend_i that reach it
        heap = []  # (-support, rend) of introns that start before the current lend
        next_to_push = 0
        for idx, (lend, rend, support) in enumerate(items):
            while next_to_push < n and starts[next_to_push] < lend:
                heapq.heappush(heap, (-supports[next_to_push], items[next_to_push][1]))
                next_to_push += 1
            # lends are visited in ascending order, so an intron ending before this one starts
            # cannot overlap any later intron either
            while heap and heap[0][1] < lend:
                heapq.heappop(heap)
            if heap:
                top[idx] = max(top[idx], -heap[0][0])
    else:
        D = container_margin
        # part 2a: lend_j in [lend_i - D, lend_i) and rend_j >= lend_i. Queries in descending
        # lend_i; introns with rend_j >= lend_i are inserted at their start-order index.
        tree = _MaxTree(n)
        by_rend = sorted(range(n), key=lambda j: -items[j][1])
        k = 0
        for idx in sorted(range(n), key=lambda i: -items[i][0]):
            lend = items[idx][0]
            while k < n and items[by_rend[k]][1] >= lend:
                tree.update(by_rend[k], supports[by_rend[k]])
                k += 1
            first = bisect.bisect_left(starts, lend - D)
            last = bisect.bisect_left(starts, lend) - 1
            if first <= last:
                top[idx] = max(top[idx], tree.query(first, last))
        # part 2b: lend_j < lend_i and rend_j in [lend_i, rend_i + D]. Queries in ascending
        # lend_i; introns with lend_j < lend_i are inserted at their rank by rend.
        rends = sorted(set(x[1] for x in items))
        tree = _MaxTree(len(rends))
        next_to_push = 0
        for idx, (lend, rend, support) in enumerate(items):
            while next_to_push < n and starts[next_to_push] < lend:
                j = next_to_push
                tree.update(bisect.bisect_left(rends, items[j][1]), supports[j])
                next_to_push += 1
            first = bisect.bisect_left(rends, lend)
            last = bisect.bisect_right(rends, rend + D) - 1
            if first <= last:
                top[idx] = max(top[idx], tree.query(first, last))

    return {
        (lend, rend): (support / top[idx] if top[idx] > 0 else 1.0)
        for idx, (lend, rend, support) in enumerate(items)
    }


class _MaxTree:
    """Point-update (keep the maximum), range-maximum segment tree over positions 0..n-1."""

    def __init__(self, n):
        self.size = 1
        while self.size < n:
            self.size *= 2
        self.t = [float("-inf")] * (2 * self.size)

    def update(self, pos, value):
        i = pos + self.size
        if value <= self.t[i]:
            return
        self.t[i] = value
        i //= 2
        while i:
            self.t[i] = max(self.t[2 * i], self.t[2 * i + 1])
            i //= 2

    def query(self, lo, hi):  # inclusive
        res = float("-inf")
        lo += self.size
        hi += self.size + 1
        while lo < hi:
            if lo & 1:
                res = max(res, self.t[lo])
                lo += 1
            if hi & 1:
                hi -= 1
                res = max(res, self.t[hi])
            lo //= 2
            hi //= 2
        return res
