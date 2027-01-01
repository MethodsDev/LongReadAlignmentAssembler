"""Rules for the single-exon (SE) graph: which unspliced reads build it, which of its
isoforms are built, and which of those are believed. Config keys: SE_graph_* and
SE_model_* in LRAA_Globals.

The spliced (ME) isoforms are built first. Most unspliced reads over them are fragments
of theirs (in 3' data, tall stacks on the last exon) and stay out of the SE graph. But a
handful of junk spliced reads in an unspliced gene (MALAT1, NEAT1) must not take the
gene's reads away, so an unspliced read is kept where the unspliced depth is several
times the spliced depth.

None of this applies to merging or to quantification alone, where the models are given.
"""

import logging
import math
from collections import Counter

import numpy as np

import LRAA_Globals
import Util_funcs

logger = logging.getLogger(__name__)

CONTAINED_SLOP = 10  # bases a read may overhang the spliced exon that contains it
CAPPED_START_WINDOW = 10  # a capped start's reads begin within this many bases of it
CAPPED_START_NEIGHBORHOOD = 100  # ... and are compared with the reads this near
CAPPED_START_MIN_READS = 5
CAPPED_START_MIN_CAPPED_FRAC = 0.3
CAPPED_START_MIN_SHARE = 0.2
END_STEP = 25  # bases either side of an end between which the depth is compared
SAME_START_DIST = 50
SAME_SITE_DIST = 25


def active():
    return LRAA_Globals.LRAA_MODE != "MERGE"


def _cfg(key):
    return LRAA_Globals.config.get(key)


# ---------------------------------------------------------------------------
# which unspliced reads enter the graph


class _Depth:
    """Weighted depth summed over any interval, from (lend, rend, weight) blocks. Holds
    the block ends only, so its size follows the reads and not the contig."""

    def __init__(self, blocks):
        blocks = np.array(blocks, dtype=float).reshape(-1, 3)
        self.origin = blocks[:, 0].min() if len(blocks) else 0.0  # keeps the sums small
        self.up = self._side(blocks[:, 0] - self.origin, blocks[:, 2])
        self.down = self._side(blocks[:, 1] + 1 - self.origin, blocks[:, 2])

    @staticmethod
    def _side(pos, w):
        order = np.argsort(pos, kind="stable")
        pos, w = pos[order], w[order]
        return (
            pos,
            np.concatenate(([0.0], np.cumsum(w))),
            np.concatenate(([0.0], np.cumsum(w * pos))),
        )

    def _before(self, x):
        """depth summed over all bases left of x"""

        def one(side):
            pos, w, wp = side
            k = np.searchsorted(pos, x)
            return w[k] * x - wp[k]

        return one(self.up) - one(self.down)

    def total(self, lends, rends):
        lends = np.asarray(lends, dtype=float) - self.origin
        rends = np.asarray(rends, dtype=float) - self.origin
        return self._before(rends + 1) - self._before(lends)


def _spliced_blocks(bam_file, sg):
    """Exon blocks of the spliced reads on the graph's strand, weighted"""
    import pysam

    blocks = list()
    lend, rend = getattr(sg, "_region_lend", None), getattr(sg, "_region_rend", None)
    with pysam.AlignmentFile(bam_file) as bam:
        reads = (
            bam.fetch(sg._contig_acc, max(0, lend - 1), rend)
            if lend and rend
            else bam.fetch(sg._contig_acc)
        )
        for read in reads:
            cigar = read.cigartuples
            if (
                not cigar
                or not any(op == 3 for op, _ in cigar)
                or read.is_secondary
                or read.is_supplementary
                or Util_funcs.transcribed_strand(read) != sg._contig_strand
                or Util_funcs.quant_discard_reason(read, sg._contig_strand) is not None
            ):
                continue
            weight = float(read.get_tag("XW")) if read.has_tag("XW") else 1.0
            start = pos = read.reference_start + 1
            for op, length in cigar:
                if op == 3:
                    blocks.append((start, pos - 1, weight))
                    pos += length
                    start = pos
                elif op in (0, 2, 7, 8):
                    pos += length
            blocks.append((start, pos - 1, weight))
    return blocks


def _capped_starts(reads, strand):
    """Positions within reach of a strong capped start among these unspliced reads: enough
    reads, enough of them capped, and a good share of the reads beginning near there."""
    baseline = _cfg("TSS_cap_G_baseline")
    if _cfg("TSS_cap_signature") != "on" or not isinstance(baseline, (int, float)):
        return frozenset()
    plus = strand == "+"
    n, capped = Counter(), Counter()
    for read in reads:
        lend, rend = read.get_alignment_span()
        pos = lend if plus else rend
        weight = read.get_normalization_weight()
        n[pos] += weight
        clip = read.orig_left_soft_clipping if plus else read.orig_right_soft_clipping
        if clip and (read.five_prime_G_run or 0) > baseline:
            capped[pos] += weight

    def near(counts, pos, dist):
        return sum(counts[p] for p in range(pos - dist, pos + dist + 1))

    good = set()
    for pos in sorted(n, key=lambda p: (-n[p], p)):
        if n[pos] < 3:
            break
        here = near(n, pos, CAPPED_START_WINDOW)
        if (
            here >= CAPPED_START_MIN_READS
            and near(capped, pos, CAPPED_START_WINDOW) >= CAPPED_START_MIN_CAPPED_FRAC * here
            and here >= CAPPED_START_MIN_SHARE * near(n, pos, CAPPED_START_NEIGHBORHOOD)
        ):
            good.update(range(pos - CAPPED_START_WINDOW, pos + CAPPED_START_WINDOW + 1))
    return frozenset(good)


def read_mask_exemption(sg, reads, bam_file, spliced_exon_itree):
    """A function (lend, rend) -> True when an unspliced read spanning lend..rend stays in
    the SE graph although spliced exons cover it (SE_graph_min_depth_ratio_over_spliced):

      - the unspliced depth over the read exceeds that ratio x the spliced depth, and
      - the read is not contained in one spliced exon, unless it begins at a strong
        capped start.

    None when the rule is off. The depths and starts are measured once, on the reads that
    build the graph, and kept on it for the later passes over other read sets."""
    ratio = _cfg("SE_graph_min_depth_ratio_over_spliced")
    if ratio is None or not active() or not reads:
        return None
    evidence = getattr(sg, "_SE_read_evidence", None)
    if evidence is None or evidence["key"] != (sg._contig_acc, sg._contig_strand):
        if bam_file is None or not hasattr(reads[0], "get_normalization_weight"):
            return None
        unspliced = [
            (*read.get_alignment_span(), read.get_normalization_weight()) for read in reads
        ]
        evidence = sg._SE_read_evidence = {
            "key": (sg._contig_acc, sg._contig_strand),
            "unspliced": _Depth(unspliced),
            "spliced": _Depth(_spliced_blocks(bam_file, sg)),
            "capped_starts": _capped_starts(reads, sg._contig_strand),
        }

    spans = sorted({tuple(read.get_alignment_span()) for read in reads})
    lends, rends = zip(*spans)
    deep = evidence["unspliced"].total(lends, rends) > ratio * evidence["spliced"].total(
        lends, rends
    )
    deep_spans = {span for span, ok in zip(spans, deep) if ok}
    starts = evidence["capped_starts"]
    plus = sg._contig_strand == "+"

    def exempt(lend, rend):
        if (lend, rend) not in deep_spans:
            return False
        contained = any(
            iv.begin - CONTAINED_SLOP <= lend and rend <= iv.end - 1 + CONTAINED_SLOP
            for iv in spliced_exon_itree[lend : rend + 1]
        )
        return not contained or (lend if plus else rend) in starts

    return exempt


# ---------------------------------------------------------------------------
# which polyA sites the graph keeps


def weak_polyA_sites(sg, sites):
    """Sites where under SE_graph_min_polyA_read_share of the reads reaching them end.
    Reads reaching: the depth just upstream, before the intronic background is taken
    off. A site at an annotated 3' end is never weak."""
    min_share = _cfg("SE_graph_min_polyA_read_share")
    if not min_share or sg._restrict_splice_type != "SE" or not active():
        return []
    depth = raw_depth(sg)
    upstream = -END_STEP if sg._contig_strand == "+" else END_STEP
    weak = list()
    for site in sites:
        pos = site.get_coords()[0]
        ending = site.get_read_support()
        reaching = max(depth[min(max(1, pos + upstream), len(depth) - 1)], ending)
        if ending < min_share * reaching and not sg._reference_endorses_polyA_site(pos):
            weak.append(site)
    return weak


def best_spliced_polyA_support(sg, pos):
    """Most reads at a polyA site of a spliced isoform whose span holds pos, sites at pos
    itself aside; 0 when there is none. The ME graph's sites inform the SE graph here;
    they are not sites of it."""
    best = 0
    plus = sg._contig_strand == "+"
    for model in sg._SE_read_encapsulation_mask or ():
        lend, rend = model.get_coords()
        end = rend if plus else lend
        if (
            lend - SAME_START_DIST <= pos <= rend + SAME_START_DIST
            and abs(end - pos) > SAME_SITE_DIST
            and model.has_PolyA()
        ):
            best = max(best, model.get_PolyA_read_count() or 0)
    return best


def raw_depth(sg):
    """The graph's unspliced depth before the intronic background was taken off"""
    raw = getattr(sg, "_raw_base_cov", None)
    return sg._contig_base_cov if raw is None else raw


# ---------------------------------------------------------------------------
# which isoforms are built


def drop_unanchored_paths(mp_counter, sg):
    """SE_graph_require_end_on_path: SE isoforms are built only from reads assigned a TSS
    or a polyA site. Input models' own paths stay."""
    if (
        not _cfg("SE_graph_require_end_on_path")
        or sg._restrict_splice_type != "SE"
        or not active()
    ):
        return
    pairs = mp_counter._multipath_counter
    n_before = len(pairs)

    def keep(pair):
        multipath, _ = pair.get_multipath_and_count()
        return any(
            str(node).startswith(("TSS:", "POLYA:")) for node in multipath.get_simple_path()
        ) or any(str(name).startswith("reftranscript") for name in multipath.get_read_names())

    for key in [key for key, pair in pairs.items() if not keep(pair)]:
        del pairs[key]
    logger.info(
        "[%s%s] SE graph: %d of %d read paths hold a TSS or polyA site",
        sg._contig_acc, sg._contig_strand, len(pairs), n_before,
    )


# ---------------------------------------------------------------------------
# which isoforms are believed


class EndEvidence:
    """What the SE graph's reads say about where a single-exon model starts and ends"""

    def __init__(self, sg):
        self.strand = sg._contig_strand
        self.depth = raw_depth(sg)
        self.cap_frac = {t.get_coords()[0]: sg._TSS_cap_frac(t) for t in sg._TSS_objs}
        self.annotated_exons = None

    def set_annotation(self, transcripts):
        """the input annotation's exons on this strand, spliced transcripts included; none
        in a run without annotation"""
        exons = sorted(
            {
                tuple(e)
                for t in transcripts or ()
                if t.get_strand() == self.strand
                for e in t.get_exon_segments()
            }
        )
        # lends, and the furthest rend up to each: an exon reaches a span when one of those
        # beginning by its rend ends at or past its lend
        self.annotated_exons = (
            (np.array([a for a, _ in exons]), np.maximum.accumulate([b for _, b in exons]))
            if exons
            else None
        )

    def on_annotated_exon(self, lend, rend):
        if self.annotated_exons is None:
            return False
        lends, furthest = self.annotated_exons
        n = int(np.searchsorted(lends, rend, side="right"))
        return n > 0 and bool(furthest[n - 1] >= lend)

    def share_ending(self, pos):
        """share of the reads reaching pos that go no further"""
        step = END_STEP if self.strand == "+" else -END_STEP
        at = lambda p: float(self.depth[min(max(1, p), len(self.depth) - 1)])
        reaching = at(pos - step)
        return 1 - at(pos + step) / reaching if reaching > 0 else 0.0

    def best_cap_frac(self, pos):
        fracs = [
            f for p, f in self.cap_frac.items() if f is not None and abs(p - pos) <= SAME_SITE_DIST
        ]
        return max(fracs) if fracs else None


def _overlap(a, b):
    return min(a[1], b[1]) - max(a[0], b[0]) + 1


def filter_by_end_evidence(transcripts, evidence):
    """SE_model_require_end_evidence: what a novel single-exon model needs, given where it
    lies among the spliced models.

      TSS and 3' evidence (polyA site or signal): kept. If a spliced model starts there
          too, it needs the signal, or most of the reads ending at its 3' end.
      TSS only: a well capped start (SE_model_min_cap_frac_TSS_only) that no spliced model
          shares.
      3' evidence only: most of the reads reaching the end stop there
          (SE_model_min_share_ending), it is not inside a spliced exon, and within a
          spliced model's span it has a polyA signal.

    A 3' end that is internally primed by LRAA's standard definition, and was kept for
    its polyA signal and dominance, needs more: the TSS (SE_model_primed_end_requires_TSS)
    or, in a run with annotation, an annotated exon on its strand that the model overlaps
    (SE_model_annotated_exon_spares_primed_end). It is then judged like any other.

    A spliced model with far fewer reads than the single-exon one (by the ratio
    SE_graph_min_depth_ratio_over_spliced) is not evidence against it. Reads here are
    those that built the models: the quant can hand a junk spliced model many ambiguous
    ones. Models holding a reference model are exempt."""
    if evidence is None or not _cfg("SE_model_require_end_evidence") or not active():
        return transcripts
    from TranscriptFiltering import reference_model_reprieved

    min_share = _cfg("SE_model_min_share_ending")
    min_cap = _cfg("SE_model_min_cap_frac_TSS_only")
    ratio = _cfg("SE_graph_min_depth_ratio_over_spliced") or 1
    primed_needs_TSS = _cfg("SE_model_primed_end_requires_TSS")
    exon_spares = _cfg("SE_model_annotated_exon_spares_primed_end")
    plus = evidence.strand == "+"
    reads = lambda t: t.get_assembly_read_support() or 0
    spliced = [
        (t.get_coords(), [tuple(e) for e in t.get_exon_segments()], reads(t))
        for t in transcripts
        if not t.is_monoexonic() and t.get_strand() == evidence.strand
    ]
    kept, tally = list(), Counter()
    for t in transcripts:
        if not t.is_monoexonic() or reference_model_reprieved(t):
            kept.append(t)
            continue
        span = lend, rend = t.get_coords()
        length = rend - lend + 1
        start, end = (lend, rend) if plus else (rend, lend)
        has_TSS, signal = t.has_TSS(), t.has_polyA_signal()
        if primed_needs_TSS and not has_TSS and t.get_polyA_IP_spared() is not None:
            on_exon = bool(exon_spares and evidence.on_annotated_exon(lend, rend))
            tally["primed end, no TSS" + (", on an annotated exon" if on_exon else ""), on_exon] += 1
            if not on_exon:
                continue
        near = [
            m
            for m in spliced
            if m[0][0] <= rend + SAME_START_DIST
            and m[0][1] >= lend - SAME_START_DIST
            and m[2] * ratio >= reads(t)
        ]
        shares_start = any(
            abs((m[0][0] if plus else m[0][1]) - start) <= SAME_START_DIST for m in near
        )
        if has_TSS and (signal or t.has_PolyA()):
            kind = "both ends"
            ok = not shares_start or signal or evidence.share_ending(end) >= min_share
        elif has_TSS:
            kind = "TSS only"
            cap = evidence.best_cap_frac(start)
            ok = cap is not None and cap >= min_cap and not shares_start
        else:
            kind = "3' end only"
            ok = (
                evidence.share_ending(end) >= min_share
                and not any(_overlap(span, e) >= 0.5 * length for m in near for e in m[1])
                and (signal or not any(_overlap(span, m[0]) > 0.5 * length for m in near))
            )
        tally[kind, ok] += 1
        if ok:
            kept.append(t)
        else:
            logger.debug("FILTERING single-exon transcript %s: %s", t.get_transcript_id(), kind)
    logger.info(
        "single-exon end evidence: %s",
        ", ".join(f"{kind} {'kept' if ok else 'dropped'} {n}" for (kind, ok), n in sorted(tally.items()))
        or "no novel single-exon models",
    )
    return kept


def filter_before_combining(SE_transcripts, ME_transcripts, SE_references, evidence):
    """filter_by_end_evidence on the SE pass's models, before they compete with the spliced
    ones for reads. One overlapping an annotated single-exon transcript by half is left to
    the filter after quantification, which knows the reference's own reads."""
    if evidence is None or not _cfg("SE_model_require_end_evidence") or not active():
        return SE_transcripts
    references = [
        r.get_coords() for r in SE_references if r.get_strand() == evidence.strand
    ]

    def on_reference(t):
        span = t.get_coords()
        return any(
            _overlap(span, r) >= 0.5 * min(span[1] - span[0] + 1, r[1] - r[0] + 1)
            for r in references
        )

    judged = [t for t in SE_transcripts if not on_reference(t)]
    judged_ids = {id(t) for t in judged}
    kept = {id(t) for t in filter_by_end_evidence(judged + list(ME_transcripts), evidence)}
    return [t for t in SE_transcripts if id(t) not in judged_ids or id(t) in kept]


def spared_shape_filters(transcript):
    """SE_model_both_ends_skip_shape_filters: a model with a TSS and a polyA site has its
    ends vouched for; the filters on how its reads stack are for models that don't."""
    return bool(
        _cfg("SE_model_both_ends_skip_shape_filters")
        and active()
        and transcript.is_monoexonic()
        and transcript.has_TSS()
        and transcript.has_PolyA()
    )


def annotated_starts(transcript, reference_ends):
    """5' ends of the single-exon reference transcripts, given as (5' end, 3' end), whose 3' end
    is within max_dist_between_alt_polyA_sites of this single-exon model's."""
    if not transcript.is_monoexonic():
        return ()
    lend, rend = transcript.get_coords()
    site = rend if transcript.get_strand() == "+" else lend
    window = _cfg("max_dist_between_alt_polyA_sites")
    return tuple(sorted(start for start, end in reference_ends if abs(end - site) <= window))


def longest_read_start(transcript, spans):
    """SE_model_open_start_from_longest_read: where a single-exon model with a polyA site and
    no called TSS starts, or None when the rule does not apply.

    The 5' end of the longest read ending at that site, so one read always runs the length
    of the model: reads that stop elsewhere have no say, and overlapping fragments cannot
    be strung together. Stray long reads are passed over: at least SE_model_trim_min_depth_
    frac of the reads ending at the site must reach the start. The most common read start
    is no guide here, 5' truncated reads pile up next to the site they were primed from.

    In a reference-guided run the 5' ends of single-exon reference transcripts ending at the
    same site compete (annotated_starts, kept in Transcript.annotated_5prime_ends): the outermost one that some read ending at the
    site reaches, to within max_dist_between_alt_TSS_sites, is the start if it lies beyond."""
    if not (
        _cfg("SE_model_open_start_from_longest_read")
        and active()
        and transcript.is_monoexonic()
        and transcript.has_PolyA()
        and not transcript.has_TSS()
    ):
        return None
    lend, rend = transcript.get_coords()
    plus = transcript.get_strand() == "+"
    site = rend if plus else lend
    window = _cfg("max_dist_between_alt_polyA_sites")
    starts = sorted(
        (a if plus else -b)
        for a, b in spans
        if a is not None and b is not None and abs((b if plus else a) - site) <= window
    )
    if not starts:
        return None
    min_reads = max(1, math.ceil((_cfg("SE_model_trim_min_depth_frac") or 0) * len(starts)))
    start = starts[min_reads - 1]
    reach = starts[0] - _cfg("max_dist_between_alt_TSS_sites")
    annotated = [p if plus else -p for p in transcript.annotated_5prime_ends]
    start = min([start] + [p for p in annotated if p >= reach])
    return min(max(start, lend), rend) if plus else max(min(-start, rend), lend)


def trim_open_end(transcript, spans):
    """SE_model_trim_min_depth_frac: a single-exon model with one called end takes the other
    from its reads: walking from the called end, the last base before their depth falls
    below this fraction of its peak. It only ever shortens the model. A polyA site alone:
    see longest_read_start."""
    min_frac = _cfg("SE_model_trim_min_depth_frac")
    if not min_frac or not active() or not spans or not transcript.is_monoexonic():
        return
    has_TSS, has_polyA = transcript.has_TSS(), transcript.has_PolyA()
    if has_TSS and has_polyA:
        return
    lend, rend = transcript.get_coords()
    start = longest_read_start(transcript, spans)
    if start is not None:
        new = (start, rend) if transcript.get_strand() == "+" else (lend, start)
        if new != (lend, rend):
            transcript.move_terminal_coords(*new)
        return
    steps = np.zeros(rend - lend + 2)
    for a, b in spans:
        a, b = max(a, lend), min(b, rend)
        if a <= b:
            steps[a - lend] += 1
            steps[b - lend + 1] -= 1
    depth = np.cumsum(steps)[:-1]
    deep = np.flatnonzero(depth >= min_frac * depth.max())
    open_end_is_5prime = not has_TSS
    if (transcript.get_strand() == "+") == open_end_is_5prime:
        new = (lend + int(deep[0]), rend)
    else:
        new = (lend, lend + int(deep[-1]))
    if new != (lend, rend):
        transcript.move_terminal_coords(*new)
