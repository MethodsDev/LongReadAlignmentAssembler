#!/usr/bin/env python
# encoding: utf-8

import sys, os, re
import subprocess
import logging
import string
import time
import pysam
import LRAA_Globals
import CountedGenes
import RdnaMask
from hashlib import blake2s

from collections import defaultdict

logger = logging.getLogger(__name__)


def aligned_base_count(read, stats=None):
    """Read bases sitting in aligned columns: M + = + X.

    A CIGAR conventionally uses either M or the =/X pair, but mixing them in one
    record is legal and minimap2 emits it -- measured at 0.32% of alignments on
    XP132160.ucsc.bam, e.g. `627=1M25=`. Taking M alone and falling back to =/X
    only when M is exactly zero therefore under-counts those records to the M
    portion, which is a silent error wherever the result is a denominator.

    Summing all three is correct for every convention at once rather than
    special-casing two of them, and needs no knowledge of whether the aligner ran
    with --eqx -- which cannot be relied on regardless: XP132160.ucsc.bam is =/X
    with a mixed tail while PBMCs_pbio.aligned.sorted.bam is 99.82% M.

    Excludes I, D and N: inserted bases occupy no reference column, deleted and
    skipped bases occupy no read base. Callers needing alignment columns rather
    than read bases add I and D themselves.
    """
    if stats is None:
        stats = read.get_cigar_stats()[0]
    return int(stats[0] + stats[7] + stats[8])


def substitution_count(read):
    """Substituted bases only, indels excluded, or None when unmeasurable.

    Callers that want "how many read bases did this alignment get wrong" need
    substitutions alone, and the two mismatch tags reach that differently:

      NM  edit distance, so inserted and deleted bases are included and must be
          subtracted out.
      nM  STAR's tag, already mismatches only, so nothing is subtracted.

    Subtracting indels from nM destroys real substitutions rather than correcting
    anything: `10M5I10M` with nM:i:2 has two substituted bases, and NM-style
    subtraction reports zero, scoring a wrong alignment as perfect. The tag read
    therefore has to determine the arithmetic, which is why this is one function
    rather than the same three lines at each call site.

    FLOOR AT ZERO, deliberately, and it should be unreachable. NM counts every
    inserted and deleted base, so NM >= I + D holds for any self-consistent
    record, with equality when nothing is substituted. Reaching the floor means
    the NM tag and the CIGAR disagree -- the record is internally inconsistent,
    not merely low quality.

    Resolving that to zero substitutions is the permissive reading, chosen to
    match how the rest of this module treats an alignment it cannot assess: a
    missing tag returns None and callers pass the read rather than fail it. A
    malformed record is no more informative than an unmeasurable one, so it gets
    the same benefit of the doubt instead of a fabricated substitution count.
    Deliberately NOT logged: this runs per alignment over tens of millions of
    records, and a warning there would either be dropped or would bury the log.
    A caller needing to know should count the condition itself, which it can,
    since NM, I and D are all still available to it.
    """
    stats = read.get_cigar_stats()[0]
    if read.has_tag("NM"):
        edits = int(read.get_tag("NM"))
        return max(0, edits - int(stats[1]) - int(stats[2]))
    if read.has_tag("nM"):
        # nM needs no subtraction, so the floor here only guards a negative tag.
        return max(0, int(read.get_tag("nM")))
    return None


def alignment_edit_count(read, stats=None):
    """Edit distance -- substitutions plus inserted and deleted bases -- or None.

    The complement of substitution_count(): same tag disambiguation, opposite
    adjustment. NM already IS an edit distance and is returned as-is. nM counts
    mismatches only, so I and D are ADDED to reach the same quantity.

    Without that addition a score built on nM charges nothing for indels, so two
    candidate alignments of one read differing only in indel content tie -- which
    defeats the comparison the score exists to make. `10M5I10M` scored 18 under
    nM:i:2 and 13 under the equivalent NM:i:7, for the same alignment. Producer
    agreement does not save it: both candidates carry nM, but each has its own I
    and D, and neither is reflected.
    """
    if stats is None:
        stats = read.get_cigar_stats()[0]
    if read.has_tag("NM"):
        return max(0, int(read.get_tag("NM")))
    if read.has_tag("nM"):
        return max(0, int(read.get_tag("nM")) + int(stats[1]) + int(stats[2]))
    return None


def alignment_per_id(read):
    """Percent identity of an alignment, or None when it cannot be determined.

    The single definition shared by everything that filters on identity. Coverage
    normalization has to apply the same floor as alignment extraction, because depth
    measured over reads the consumer rejects yields acceptance probabilities -- and so
    XW weights -- for a coverage level nothing downstream sees. Two implementations
    that agree today drift tomorrow, and the failure is silent: the bam still looks
    normalized, its weights are just wrong.

    None means no mismatch tag was present, which callers treat as passing rather than
    failing -- absence of evidence is not evidence of a bad alignment.
    """
    # The denominator must be the same set of alignment columns that NM counts
    # edits over, or the ratio is not a fraction and the result is not bounded.
    # NM is an edit distance: mismatched bases PLUS inserted bases PLUS deleted
    # bases. So the denominator is M + = + X + I + D. N is excluded deliberately
    # -- a reference skip is an intron, not an edit, and NM does not count it.
    #
    # Two distinct defects were measured here, both silent. Figures below are from
    # the FINAL remeasurement with this definition in place, comparing all three
    # candidate denominators on the same samples -- earlier drafts of this comment
    # quoted intermediate numbers taken before defect 2 was found.
    #
    # 1. Aligned bases were taken as M alone, falling back to =/X only when M was
    #    exactly zero. A CIGAR conventionally uses either M or the =/X pair, but
    #    mixing them in one record is legal and minimap2 emits it. On
    #    XP132160.ucsc.bam (46,123,848 records, 1-in-50 sample = 922,477) 0.3209%
    #    of alignments carry a few M ops among many =/X ops, e.g. `627=1M25=`:
    #    653 aligned bases and 99.85% identity, scored as 1 aligned base and
    #    0.0%, so every consumer applying a floor discarded it. Values reached
    #    -13900%.
    #
    # 2. Excluding I and D while NM counts them left the result unbounded even for
    #    records with a single CIGAR convention. On PBMCs_pbio.aligned.sorted.bam,
    #    99.82% M-op records with ZERO mixed CIGARs, 0.0320% of alignments still
    #    came out negative from indel-heavy alignments whose NM exceeded their
    #    aligned-base count. Fixing defect 1 alone did not touch these.
    #
    # Effect of the two fixes together, apparent-vs-genuine below an 80% floor on
    # SBX and a 97% floor on PacBio:
    #
    #                   below floor    negatives    median      min
    #   SBX   old         0.5280%       0.2866%     99.5305   -13900.00
    #         M+=+X       0.2089%       0.0212%     99.5338     -308.38
    #         final       0.1767%       0.0000%     99.5345       18.75
    #   PB    old         1.7673%       0.0320%     99.8473     -514.42
    #         M+=+X       1.7673%       0.0320%     99.8473     -514.42
    #         final       1.7392%       0.0000%     99.8476       14.00
    #
    # So 0.3513% of all SBX alignments and 0.0281% of PacBio's were being wrongly
    # discarded, and two thirds of everything appearing to fail SBX's floor was
    # these defects rather than poor alignment. Medians move by ten-thousandths,
    # so the tail is repaired without shifting the central distribution.
    #
    # The two corpora use OPPOSITE conventions -- SBX is =/X with a mixed tail,
    # PacBio is M -- so neither can be assumed and the presence of --eqx on the
    # aligner's @PG line does not settle it.
    #
    # This is GAP-AWARE percent identity: every edit, gaps included, over the
    # alignment's full length, gaps included.
    #
    #   100 - (mismatches + inserted + deleted) / (M + = + X + I + D) * 100
    #
    # Both parts of that have to move together. The defect was a numerator that
    # counted gaps over a denominator that did not, which is neither the gap-aware
    # nor the gap-excluded definition and is why the result could leave [0, 100].
    #
    # NM and nM reach the numerator differently and alignment_edit_count() is what
    # reconciles them: NM already IS mismatches + I + D, while nM counts
    # MISMATCHES ONLY and has I + D added. Using nM raw over the aligned bases
    # alone would compute a gap-EXCLUDED identity -- a different metric under the
    # same name, silently selected by which aligner wrote the bam. Measured on
    # `10M5I10M`: 90.0 gap-excluded against 72.0 gap-aware, for one alignment.
    #
    # The result is therefore tag-independent, and agrees exactly with
    # IsoformReadRescue._gap_aware_identity(), which reaches the same quantity by
    # the algebraically equivalent route of matched bases over span. That equality
    # is asserted in test_alignment_per_id_mixed_cigar.py; it is the only thing
    # keeping two modules' definitions from drifting apart again.
    #
    # Bounded by arithmetic rather than by input: mismatches <= M+=+X, insertions
    # = I and deletions = D, so the numerator cannot exceed the denominator under
    # either tag. One caveat belongs to nM's own definition -- STAR documents it
    # as mismatches per PAIRED read, summed across both mates, while this CIGAR
    # describes one mate, so for a proper pair the numerator can exceed this
    # record's alignment length. Not guarded against, because one record cannot
    # resolve it; quant_discard_reason() already rejects improper pairs, and this
    # codebase's inputs are long single-end reads.
    stats = read.get_cigar_stats()[0]  # once: every read passes here
    edit_count = alignment_edit_count(read, stats)
    if edit_count is None:
        return None
    alignment_length = aligned_base_count(read, stats) + int(stats[1]) + int(stats[2])
    if alignment_length == 0:
        return None
    return 100 - (edit_count / alignment_length) * 100


def alignment_passes_per_id(read, min_per_id):
    """Whether this alignment clears the identity floor. No floor, or no tag, passes."""
    if not min_per_id or min_per_id <= 0:
        return True
    per_id = alignment_per_id(read)
    return per_id is None or per_id >= min_per_id


def retrieve_contig_seq_from_fasta_file(contig_acc, fasta_filename):

    # samtools faidx <fasta> <region>
    attempts = 3
    contig_seq_str = None
    last_error = None

    for attempt in range(1, attempts + 1):
        try:
            # argv list, no shell: contig names such as 'gi|68711' (pipes, and any
            # other shell metacharacter) must reach samtools verbatim.
            contig_seq_str = subprocess.check_output(
                ["samtools", "faidx", fasta_filename, contig_acc],
                encoding="utf-8",
            )
            break
        except subprocess.CalledProcessError as exc:
            last_error = exc
            logger.warning(
                "samtools faidx failed for %s (attempt %d/%d): %s",
                contig_acc,
                attempt,
                attempts,
                exc,
            )
            if attempt < attempts:
                time.sleep(1 * attempt)

    if contig_seq_str is None:
        raise last_error

    contig_seq_str = contig_seq_str.upper()
    contig_seq_str = contig_seq_str.split("\n")
    contig_seq_str = contig_seq_str[1:]
    contig_seq_str = "".join(contig_seq_str)

    contig_seq_str = re.sub("\\s", "", contig_seq_str)  # just in case

    register_contig_seq_for_strand_check(contig_acc, contig_seq_str)

    return contig_seq_str


# The contig sequence the ts corroboration check reads, registered by whoever loaded
# it rather than threaded through every Pretty_alignment and utility that asks a read
# for its strand. ONE entry: callers process a contig at a time, and holding every
# contig of a genome would cost gigabytes for a check that only ever looks at the
# read in hand.
_contig_seq_for_strand_check = (None, None)


def register_contig_seq_for_strand_check(contig_acc, contig_seq_str):
    global _contig_seq_for_strand_check
    _contig_seq_for_strand_check = (contig_acc, contig_seq_str)


def contig_seq_for_strand_check(contig_acc):
    """The registered sequence for `contig_acc`, or None if a different one is held.

    None means the flip cannot be corroborated, NOT that it is corroborated: see
    transcribed_strand.
    """
    held_acc, held_seq = _contig_seq_for_strand_check
    return held_seq if held_acc is not None and held_acc == contig_acc else None


def ts_flip_is_corroborated(read, flipped_strand, contig_seq_str):
    """Does EVERY junction of this read carry a canonical motif on `flipped_strand`?

    minimap2 picks `ts` by SCORING splice motifs (`-u b` tries both orientations and
    keeps the better), so it reports a preference even where neither orientation is
    canonical, and that preference can be backwards. This asks the stricter question
    the graph itself asks -- Intron.check_canonical_splicing, exact GT-AG/GC-AG/AT-AC
    pairs.

    EVERY junction must resolve, and all must resolve to `flipped_strand`. A junction
    canonical in NEITHER orientation is not neutral here, it is missing evidence, and
    the question being answered is whether to move a read off the strand it aligned to.
    MEASURED: SIRV107 is annotated on the minus strand yet its two junctions read
    GT..AG (canonical on PLUS) and CT..AG (canonical in neither) -- so "some junction
    agrees and none disagrees" endorses exactly the flip that loses all 11 of its
    reads. Requiring the unresolvable junction to resolve is what keeps them.

    An unspliced read has no junctions and so cannot corroborate anything; minimap2
    emits `ts` in splice mode only, so that case does not normally arise.
    """
    from GenomeFeature import Intron

    cigartuples = read.cigartuples
    if not cigartuples:
        return False

    n_junctions = 0
    ref_pos = read.reference_start  # 0-based
    for op, length in cigartuples:
        if op in (0, 2, 7, 8):  # M, D, =, X consume the reference
            ref_pos += length
        elif op == 3:  # N, an intron
            n_junctions += 1
            motif_strand = Intron.check_canonical_splicing(
                ref_pos + 1, ref_pos + length, contig_seq_str
            )
            if motif_strand != flipped_strand:
                return False
            ref_pos += length

    return n_junctions > 0


def coordpairs_overlap(coordset_A, coordset_B):

    A_lend, A_rend = coordset_A

    B_lend, B_rend = coordset_B

    if A_lend <= B_rend and A_rend >= B_lend:
        return True
    else:
        return False


def get_num_overlapping_bases(coordset_A, coordset_B):

    if not coordpairs_overlap(coordset_A, coordset_B):
        return 0

    coords = sorted([coordset_A[0], coordset_A[1], coordset_B[0], coordset_B[1]])
    overlap_len = coords[2] - coords[1] + 1

    return overlap_len


def get_read_name_include_sc_encoding(pysam_read_alignment):

    cell_barcode_tag = LRAA_Globals.config["cell_barcode_tag"]
    read_umi_tag = LRAA_Globals.config["read_umi_tag"]

    read = pysam_read_alignment
    if read.has_tag(cell_barcode_tag) and read.has_tag(read_umi_tag):
        cell_barcode = read.get_tag(cell_barcode_tag)
        umi = read.get_tag(read_umi_tag)
        read_name = "^".join([cell_barcode, umi, read.query_name])
        return read_name
    else:
        return read.query_name


# CIGAR operation 'N' = skipped region from the reference, ie. an intron.
# Introns are identified from the CIGAR rather than from read.get_blocks(),
# because get_blocks() reports an identical gap for a deletion ('D') as for an
# intron of the same length, and additionally splits blocks at insertions.
# The 'N' operations are exactly the introns, terminal and internal alike.
INTRON_CIGAR_OP = 3


def get_longest_intron_length(read):
    """length of the longest intron (CIGAR 'N' operation) of the read, or zero if unspliced"""

    cigartuples = read.cigartuples
    if cigartuples is None:
        return 0

    longest_intron_length = 0
    for cigar_op, cigar_op_length in cigartuples:
        if cigar_op == INTRON_CIGAR_OP and cigar_op_length > longest_intron_length:
            longest_intron_length = cigar_op_length

    return longest_intron_length


def has_disqualifying_long_intron(read, max_intron_length):
    """True when the read carries an intron the pipeline declines to model.

    An intron of exactly max_intron_length is acceptable; one base longer is not,
    matching the thresholds enforced in Pretty_alignment and Splice_graph.
    max_intron_length <= 0 disables intron length filtering.

    This is the single implementation of the intron-length rule.  It governs both
    the splice-graph input (util/separate_bam_by_strand.py) and read assignment
    (Bam_alignment_extractor), so the two always see one record set.
    """

    if max_intron_length <= 0:
        return False

    return get_longest_intron_length(read) > max_intron_length


def transcribed_strand(read):
    """Transcribed strand of a read, '+' or '-'.

    minimap2 (splice mode) reports the transcribed orientation in the read-relative
    ``ts`` tag: ``ts:A:+`` means the transcript runs the same direction the read
    aligned, ``ts:A:-`` the opposite. Combined with the aligner's own strand that
    gives the ABSOLUTE transcribed strand -- which is what LRAA assigns reads by,
    and which for UNSTRANDED cDNA is NOT the aligned strand: the flag reports which
    cDNA strand was sequenced, not which strand was transcribed, so an antisense
    read of a + gene aligns reverse yet carries ``ts:A:-`` (transcript = +).

    Reads with no usable ``ts`` (unspliced, ``ts:A:?``, or a non-minimap2 bam) fall
    back to the aligned strand -- the historical behavior. For a genuinely stranded
    library (dRNA, oriented cDNA) ``ts`` agrees with the flag, so this is a no-op
    there; only unstranded cDNA changes.

    A FLIP IS CORROBORATED BEFORE IT IS APPLIED. ``ts:A:-`` moves a read to the other
    strand, and minimap2 picks ``ts`` by scoring splice motifs (``-u b`` tries both
    orientations and keeps the better), so it states a preference even where neither
    orientation is canonical -- and that preference is sometimes backwards. MEASURED on
    the SIRV benchmark: of 71 reads on SIRV1, 11 carry ``ts:A:-`` while aligning
    reverse, all 11 are simulated from SIRV107 which is a MINUS strand transcript, and
    trusting the tag moved every one of them to ``+`` where they matched nothing --
    SIRV107 fell from 11 reads to 0 and the quant correlation from 1.000 to 0.951.
    So a flip additionally requires the read's own junctions to carry a canonical
    motif on the strand being flipped TO. Without that agreement, or without a
    registered contig sequence to check against, the aligned strand stands: an
    unverifiable flip is the case that loses reads outright.

    ``ts:A:+`` needs no corroboration -- it moves nothing.

    This is the TRANSCRIPT orientation, distinct from ``read.is_reverse`` (the
    aligned/sequenced orientation, left untouched). Since SAM stores SEQ in the
    forward-genomic frame, every transcript-geometry decision -- which strand-graph
    a read joins, and which end carries the polyA/TSS -- keys on THIS, not the flag.
    """
    aligned = "-" if read.is_reverse else "+"
    try:
        ts = read.get_tag("ts") if read.has_tag("ts") else None
    except Exception:
        ts = None
    if ts != "-":
        return aligned

    flipped = "+" if aligned == "-" else "-"
    contig_seq_str = contig_seq_for_strand_check(read.reference_name)
    if contig_seq_str is None:
        return aligned
    return flipped if ts_flip_is_corroborated(read, flipped, contig_seq_str) else aligned


def alignment_class_discard_reason(read, contig_strand, min_mapping_quality):
    """The part of quant_discard_reason that asks only what KIND of record this is.

    Shared with the count-only gene counter (CountedGenesQuant), which takes the reads
    that pass this and then fail on the mask, and applies none of the later tests.
    """
    if read.is_unmapped:
        return "unmapped"
    if read.reference_id < 0:
        return "no_chromosome"
    # Truthiness, not `is not None`.  The other two members of this predicate
    # family -- extract_contig_region_inputs.retained_for_extraction and its
    # load_gtf -- already read a falsy strand as "any orientation", which is what
    # an already strand-split bam wants.  This one alone demanded an exact match,
    # so a caller passing "" got wrong_strand for EVERY record while the looser
    # predicate beside it kept them all.  That is not a stricter subset, it is an
    # empty one, and it silently emptied the severed-alignment bam for every run
    # of the chunked pipeline, which omits --strand by design.
    if contig_strand:
        # By the TRANSCRIBED strand (ts tag, fallback aligned flag), not the raw
        # flag: an antisense-sequenced cDNA read of a contig_strand transcript must
        # be kept for it, not rejected as wrong_strand for how it happened to align.
        if transcribed_strand(read) != contig_strand:
            return "wrong_strand"
    if read.mapping_quality < min_mapping_quality:
        return "min_mapping_quality"
    if read.is_paired and not read.is_proper_pair:
        return "improper_pair"
    if read.is_duplicate:
        return "duplicate"
    if read.is_qcfail:
        return "qcfail"
    if read.is_supplementary:
        return "supplementary"
    if read.is_secondary:
        return "secondary"
    return None


def quant_discard_reason(
    read,
    contig_strand=None,
    max_intron_length=None,
    min_mapping_quality=None,
    min_per_id=None,
    rdna_mask=None,
    counted_genes_mask=None,
):
    """Why quantification would discard this alignment, or None if it keeps it.

    The full retention policy Bam_alignment_extractor applies, in one callable
    place.  Reasons are the keys its discard counter uses, so a caller can report
    them in the same vocabulary.

    This exists because the policy was previously only expressed inline inside the
    extractor's fetch loop, which meant nothing else could ask the question and
    every other consumer reimplemented an approximation instead.  Cut selection's
    ``retained_for_extraction`` is a deliberate superset -- it omits mapping
    quality and percent identity, which is sound for BOUNDING the cost of a cut,
    since over-counting only biases toward safer positions.  It is not sound for
    naming the alignments quantification will actually use: a read this predicate
    rejects is one no downstream stage ever sees, so attributing anything to it is
    a false positive.

    Percent identity is cheap here -- CIGAR stats plus the NM/nM tag, no sequence
    -- so there is no cost argument for leaving it out.

    ``rdna_mask`` follows the same "None reads the config default" convention as
    every other threshold here: None looks up ``config["rdna_mask_intervals"]``,
    the {contig: IntervalTree} RdnaMask.build_rdna_mask_bed populates at startup
    (or None, when masking found nothing or was disabled), rather than requiring
    every caller to thread it through explicitly. See RdnaMask.read_overlaps_mask.

    ``counted_genes_mask`` likewise defaults to ``config["counted_genes_mask_intervals"]``:
    the spans of the count-only genes, whose reads are counted apart from isoform
    quantification (pylib/CountedGenes.py). Checked before the long-intron and identity
    tests, so a read of those genes is never reported, or offered to rescue, as either.
    """

    if max_intron_length is None:
        max_intron_length = LRAA_Globals.config["max_intron_length"]
    if min_mapping_quality is None:
        min_mapping_quality = int(LRAA_Globals.config["min_mapping_quality"])
    if min_per_id is None:
        min_per_id = LRAA_Globals.config["min_per_id"]
    if rdna_mask is None:
        rdna_mask = LRAA_Globals.config.get("rdna_mask_intervals")
    if counted_genes_mask is None:
        counted_genes_mask = LRAA_Globals.config.get("counted_genes_mask_intervals")

    reason = alignment_class_discard_reason(read, contig_strand, min_mapping_quality)
    if reason is not None:
        return reason
    if rdna_mask and RdnaMask.read_overlaps_mask(read, rdna_mask):
        return "rdna_masked"
    if counted_genes_mask and CountedGenes.read_is_masked(
        read, contig_strand or transcribed_strand(read), counted_genes_mask
    ):
        return "counted_gene"
    if has_disqualifying_long_intron(read, max_intron_length):
        return "long_intron"
    # Cheap CIGAR shape test first; only the small minority of alignments whose
    # terminal block sits behind a junction reach the sequence.
    if not LRAA_Globals.config[
        "no_exclude_polyA_terminal_segment"
    ] and has_polyA_terminal_exon_segment(read):
        return "polyA_terminal_segment"

    # Absent NM and nM there is nothing to measure, and the extractor keeps the
    # read rather than guessing; identical behaviour here.
    #
    # Delegated to alignment_per_id rather than recomputed. This was an inline
    # copy of the formula, which is how the floor came to differ by code path:
    # the copy kept the M-only aligned-base count after the shared definition
    # was corrected, so the same read could be discarded here and kept by the
    # extractor. If it must ever diverge again, it needs a different NAME, not a
    # second implementation of this one.
    per_id = alignment_per_id(read)
    if per_id is not None and per_id < min_per_id:
        return "low_perID"

    return None


def retained_for_quantification(read, contig_strand=None, **kwargs):
    """True when quantification would use this alignment.  See quant_discard_reason."""

    return quant_discard_reason(read, contig_strand, **kwargs) is None


def frac_base_composition(nuc_seq, nuc_base):

    assert len(nuc_seq) > 0, "Error, nuc_seq is empty"

    counter = 0

    for char in nuc_seq:
        if char.upper() == nuc_base.upper():
            counter += 1

    frac_base = counter / len(nuc_seq)

    return frac_base

def has_polyA_terminal_exon_segment(
    read,
    max_segment_length=None,
    min_length=None,
    min_base_frac=None,
):
    """True when this alignment's terminal exon segment is a landed polyA tail.

    An untrimmed polyA tail is not always soft-clipped.  In splice mode the
    aligner can place it on a genomic A-run far downstream, joined by a spurious
    intron, at which point it is an aligned block and the soft-clip polyA
    handling in Pretty_alignment never examines it.  The alignment then reports a
    3' end kilobases past the real one and contributes a junction no transcript
    has.

    The signature is a SHORT terminal aligned block, behind an N, whose read
    bases are almost all A -- or almost all T at the left end of a reverse
    alignment, since SAM stores the sequence genome-forward and a polyA tail
    reads as polyT there.  This mirrors the base convention already used for
    soft-clipped tails in Pretty_alignment._set_read_soft_clipping_info.

    Requiring the preceding op to be N is what keeps this narrow: a terminal
    block that is simply the end of the transcript has no junction behind it and
    is left alone, which is the large majority of alignments.

    Thresholds default to the config, reusing the same two constants that define
    "this tail is polyA" for the soft-clip path so the two cannot disagree.
    """

    if max_segment_length is None:
        max_segment_length = LRAA_Globals.config["max_polyA_terminal_segment_length"]
    if min_length is None:
        min_length = LRAA_Globals.config["min_PolyA_ident_length"]
    if min_base_frac is None:
        min_base_frac = LRAA_Globals.config[
            "min_soft_clip_PolyA_base_frac_for_conversion"
        ]

    cigar_tuples = read.cigartuples
    if not cigar_tuples or len(cigar_tuples) < 3:
        return False

    M, I, D, N, S, H = 0, 1, 2, 3, 4, 5
    ALIGNED = (M, 7, 8)  # M, =, X
    QUERY_CONSUMING = (M, I, S, 7, 8)

    # The terminal exon segment sits at the read's 3' end: the right end of a
    # forward alignment, the left end of a reverse one.  SAM stores the sequence
    # genome-forward, so a polyA tail reads as polyT at a reverse alignment's
    # left end -- the same base convention as the soft-clip path.
    if read.is_reverse:
        idx, step, base = 0, 1, "T"
    else:
        idx, step, base = len(cigar_tuples) - 1, -1, "A"

    n_ops = len(cigar_tuples)

    # skip clipping outside the terminal aligned block
    while 0 <= idx < n_ops and cigar_tuples[idx][0] in (S, H):
        idx += step
    if not (0 <= idx < n_ops) or cigar_tuples[idx][0] not in ALIGNED:
        return False

    # Walk inward accumulating the terminal EXON SEGMENT.  Short indels do not
    # end an exon, so an aligned block reached across an I or a D belongs to the
    # same segment; only an N ends it.  Requiring N immediately inside the last
    # aligned block missed the common `...N 1I 15M` shape entirely.
    seg_ops = []
    seg_len = 0
    i = idx
    saw_junction = False
    while 0 <= i < n_ops:
        code, length = cigar_tuples[i]
        if code in ALIGNED:
            seg_ops.append(i)
            seg_len += length
        elif code == N:
            saw_junction = True
            break
        elif code in (I, D):
            pass  # interior to the segment
        else:
            break  # S/H: reached the read end without a junction
        i += step

    # A terminal segment with no junction behind it is simply where the
    # transcript ends; the soft-clip polyA handling already covers that case.
    if not saw_junction or not seg_ops:
        return False
    if seg_len < min_length or seg_len > max_segment_length:
        return False

    # Only now the sequence: decoding it costs more than all of the above, and few
    # alignments get here.
    read_sequence = read.query_sequence
    if not read_sequence:
        return False

    # query offset of each cigar op, so the segment's read bases can be recovered
    q_offsets = []
    q = 0
    for code, length in cigar_tuples:
        q_offsets.append(q)
        if code in QUERY_CONSUMING:
            q += length

    seg_seq = "".join(
        read_sequence[q_offsets[j] : q_offsets[j] + cigar_tuples[j][1]]
        for j in sorted(seg_ops)
    )
    if len(seg_seq) < min_length:
        return False

    return frac_base_composition(seg_seq, base) >= min_base_frac


def looks_internally_primed(
    contig_seq_str, three_prime_pos, strand, check_length=20
):
    """True when the genome immediately 3' of `three_prime_pos` is itself A-rich in
    transcript sense: the oligo-dT primer had a template to bind without any
    post-transcriptional tail, so the 3' end is an internal-priming artifact rather
    than a cleavage site.

    `three_prime_pos` is the 1-based genomic coordinate of the 3'-most transcribed base
    -- a transcript's rend on '+' and its lend on '-', or equally a candidate PolyA
    site's coordinate. The test fires on either a diffuse A-run (>= 12 of the 20
    downstream bases) or a hexamer of A's within the first 8, and, with
    internal_priming_polyASite_rule (default on), also on >= 7 A's or an A-hexamer within
    the first 10 (the PolyASite atlas's filter).

    Single definition, called from two stages: the PolyA candidate gate in
    Splice_graph._incorporate_PolyA_objects, which stops an A-rich read-derived
    candidate becoming a vertex, and
    TranscriptFiltering.filter_internally_primed_transcripts, which judges the emitted
    model's own terminus. Copying the rule into either caller is what would let the two
    drift apart.
    """

    if strand not in {"+", "-"}:
        raise ValueError("Strand must be '+' or '-'")

    target_base = "A" if strand == "+" else "T"
    target_polyA_motif = target_base * 6

    contig_length = len(contig_seq_str)

    if strand == "+":
        start = three_prime_pos + 1
        end = start + check_length - 1
    else:
        end = three_prime_pos - 1
        start = end - check_length + 1

    # ensure coordinates within contig bounds
    start = max(1, start)
    end = min(end, contig_length)

    extracted_long_sequence = contig_seq_str[start - 1 : end].upper()
    extracted_short_sequence = (
        extracted_long_sequence[-8:] if strand == "-" else extracted_long_sequence[0:8]
    )

    if (
        extracted_long_sequence.count(target_base) >= 12
        or target_polyA_motif in extracted_short_sequence
    ):
        return True

    # internal_priming_polyASite_rule: also the PolyASite atlas's own internal-priming
    # filter, >= 7 A's or an A-hexamer within the first 10 downstream bases.
    if LRAA_Globals.config.get("internal_priming_polyASite_rule", True):
        first_ten = (
            extracted_long_sequence[-10:]
            if strand == "-"
            else extracted_long_sequence[0:10]
        )
        if first_ten.count(target_base) >= 7 or target_polyA_motif in first_ten:
            return True

    return False


def downstream_A_count(contig_seq_str, three_prime_pos, strand, length=10):
    """A's (T's on '-') in the `length` genomic bases immediately 3' of
    `three_prime_pos` in transcript sense; same coordinate convention as
    looks_internally_primed."""
    if strand not in {"+", "-"}:
        raise ValueError("Strand must be '+' or '-'")
    if strand == "+":
        start = three_prime_pos + 1
        end = start + length - 1
    else:
        end = three_prime_pos - 1
        start = end - length + 1
    start = max(1, start)
    end = min(end, len(contig_seq_str))
    if end < start:
        return 0
    return contig_seq_str[start - 1 : end].upper().count("A" if strand == "+" else "T")


def get_hash_code(input_string):
    hash_object = blake2s(digest_size=11)
    hash_object.update(input_string.encode("utf-8"))
    hex_digest = hash_object.hexdigest()
    hex_digest = str(hex_digest)

    return hex_digest


def format_splice_compatible_id_set(id_sets, transcript_id):
    """Render one transcript's splice-compat-containment/contained-by entry.

    Shared by Quantify.report_quant_results (the default path) and
    StreamingQuant.write_expr (the --stream_reads path) so the two format the
    splice_compat_contained/splice_contained_by columns identically -- both are sets
    of transcript ids, whose iteration order is unspecified, so sorted() rather than
    set order makes the column reproducible between runs and byte-identical between
    the two quant paths. Absent from the map (no relationship recorded) prints "",
    not "{}", matching how neither path emits an entry for it in the first place.
    """
    if transcript_id not in id_sets:
        return ""
    return "{" + ",".join(sorted(id_sets[transcript_id])) + "}"


def file_identity_token(path):
    """Short digest of which file this is and whether it has changed since.

    The resolved path separates two inputs that happen to share a basename; size
    and modification time catch one replaced in place. Contents are deliberately
    not hashed: these bams run to gigabytes, and reading one on every startup
    would cost more than the step being cached, to cover a case the stat pair
    already covers.
    """
    resolved = os.path.realpath(path)
    try:
        stat_result = os.stat(resolved)
        identity = "{}:{}:{}".format(
            resolved, stat_result.st_size, stat_result.st_mtime_ns
        )
    except OSError:
        # A missing input is the caller's problem to report; naming it by path
        # alone keeps this from raising first and obscuring that.
        identity = resolved

    return get_hash_code(identity)[:12]


def normalizer_junction_rule(genome_fa, gtf=None):
    """(arguments for normalize_bam_by_strand.py, token for a cache name) for the config's
    rule on which rare junctions keep their reads at extreme depth
    (normalize_junction_min_frac_of_depth); ([], None) when it is off."""
    min_frac = LRAA_Globals.config.get("normalize_junction_min_frac_of_depth")
    if min_frac is None:
        return [], None
    min_reads = int(LRAA_Globals.config["min_intron_support"])
    if not LRAA_Globals.config["require_canonical_splice_motif"]:
        genome_fa = None
    args = [
        "--junction_min_frac_of_depth", str(min_frac),
        "--junction_min_reads", str(min_reads),
    ]
    if genome_fa:
        args += ["--genome_fa", os.path.abspath(genome_fa)]
    if gtf:
        args += ["--gtf", os.path.abspath(gtf)]
    token = "drop{:g}_{}_{}_{}".format(
        float(min_frac),
        min_reads,
        "motif" if genome_fa else "nomotif",
        file_identity_token(gtf) if gtf else "nogtf",
    )
    return args, token


def splice_graph_norm_cache_stem(
    base_root,
    normalize_max_cov_level,
    source_bam,
    max_intron_length,
    min_per_id,
    min_mapping_quality,
    depth_window,
    random_seed,
    window_origin,
    scope,
    rdna_mask_bed,
    counted_genes_mask_bed=None,
    junction_rule_token=None,
):
    """Name for a normalized bam and its work directory.

    Everything that determines the contents belongs in the name, because a hit is taken on
    trust and nothing downstream can audit it -- and because the driver returns on seeing
    this stem's checkpoint, it never runs the utility and so never consults the utility's
    own finer-grained token. Anything missing here is invisible.

    Every parameter is therefore required rather than defaulted: a caller that forgets one
    would key a bam by a name that does not describe it, and the omission would surface as
    a silently reused cache rather than an error.

    The method matters most: reads selected by an algorithm no longer in the tree are
    undetectable once written, since a bam from the read-start-binning era carries no
    weight tag and an untagged read correctly weighs 1.

    The source is identified by content fingerprint rather than by name. base_root is only
    a basename, so without this a second input called sample.bam from a different
    directory, or the same path regenerated, would land on the cache built for the first.

    The target depth is here for the same reason, and it also scopes the work directory,
    whose checkpoints would otherwise let a run at one depth reuse the strand split and
    merge performed for another.

    The intron cap decides which records the strand split emits at all, so two runs
    differing only in --max_intron_length produce different normalized bams and must not
    share a name.

    The identity floor and the mapping-quality floor decide which records count toward
    depth and which get written. The identity floor is why a HiFi run must not share a
    cache with a default one: 97 against 80 admits a materially different read population.
    The mapping-quality floor is whichever value the consumer will actually enforce, which
    under the quant stage is --min_mapping_quality_for_final_quant rather than
    --min_mapping_quality.

    The window, the seed and the window origin change the contents too -- the seed salts
    the per-read acceptance draw, while the window and its origin both move the
    depth-window boundaries and so decide which reads survive. The driver holds them fixed
    today, which is exactly why omitting them would be easy and would go unnoticed until
    someone changed a default.

    ``scope`` names WHICH PART of ``source_bam`` was read: ``None`` for the whole file,
    else an iterable of contig names the read was restricted to. Gated to render inert
    (``"none"``, the same convention ``window_origin`` uses for "unset") rather than simply
    omitted when unrestricted, so today's whole-source callers keep today's names. Without
    this field, normalizing a contig directly from a shared whole-genome bam would collide
    on the exact name a whole-bam normalization of the same file already uses -- two
    different outputs sharing one cache key -- which is silent in exactly the way this
    function's own docstring says every other field must not be. Each name is trusted
    pre-sanitized, the same contract ``base_root`` already has; sorted here so the caller's
    argument order is not another axis the key would need to track separately.

    ``rdna_mask_bed`` is the BED of excluded regions RdnaMask.build_rdna_mask_bed
    wrote (or None, when masking is disabled or found nothing for this genome):
    it decides which reads pass_2 counts as depth and which it writes, exactly as
    min_per_id and min_mapping_quality do, so a bam normalized under one mask
    state must not be reused under another. "none" rather than omitted, for the
    same reason window_origin renders "none": a caller that forgot to pass a
    real path must not collide with one that legitimately has no mask.

    ``counted_genes_mask_bed`` (CountedGenes) decides the same thing. It is optional: it
    is named only when set, so runs without it keep their names. Likewise
    ``junction_rule_token`` (normalizer_junction_rule).
    """
    if scope is None:
        scope_token = "none"
    else:
        sorted_scope = sorted(scope)
        if not sorted_scope:
            raise ValueError(
                "scope must be None (unrestricted) or a non-empty iterable of contig "
                "names; an empty iterable names neither"
            )
        joined = "+".join(sorted_scope)
        # Bounded rather than always literal: --restrict_to_chromosomes can name dozens
        # of contigs, and a stem long enough to exceed a filesystem's path-component
        # limit would fail every caller rather than only the caller that hit it. The
        # common case -- one contig from --contig or --region -- stays fully readable.
        scope_token = (
            joined
            if len(joined) <= 80
            else "{}contigs.{}".format(
                len(sorted_scope), get_hash_code(joined)[:12]
            )
        )
    return "{}.norm_{}.maxintron_{}.{}.pid{}.mapq{}.w{}.s{}.o{}.scope{}.rdna{}.{}".format(
        base_root,
        normalize_max_cov_level,
        max_intron_length,
        LRAA_Globals.SPLICE_GRAPH_NORMALIZATION_METHOD,
        ("%g" % float(min_per_id or 0)),
        int(min_mapping_quality or 0),
        int(depth_window),
        int(random_seed),
        # "none" rather than 0: an unset origin anchors the grid per contig on the first
        # aligned base seen there, which is a different placement from the absolute grid
        # at 0, and collapsing the two here would let them share one cached bam.
        ("none" if window_origin is None else int(window_origin)),
        scope_token,
        (
            "none" if rdna_mask_bed is None else file_identity_token(rdna_mask_bed)
        )
        + (
            ".counted{}".format(file_identity_token(counted_genes_mask_bed))
            if counted_genes_mask_bed
            else ""
        )
        + (".junc{}".format(junction_rule_token) if junction_rule_token else ""),
        file_identity_token(source_bam),
    )


def available_cpus():
    """Number of CPUs this process may actually run on.

    `os.cpu_count()` reports the machine's CPUs, not the ones the process is allowed to
    use. Under a cpuset -- every container runtime, Slurm with `--cpus-per-task`, taskset
    -- those differ, and sizing a thread pool from `cpu_count()` oversubscribes by the
    ratio between them: 4x for 4 cpus granted out of 16 present.

    `os.sched_getaffinity` is the affinity-aware count but exists only on Linux, so it is
    probed rather than assumed. `os.cpu_count()` can itself return None when the count is
    indeterminable, hence the floor of 1.
    """

    get_affinity = getattr(os, "sched_getaffinity", None)
    if get_affinity is not None:
        try:
            return max(1, len(get_affinity(0)))
        except OSError:
            pass

    return max(1, os.cpu_count() or 1)


def cgroup_cpu_quota(root="/sys/fs/cgroup"):
    """Whole cores granted by this process's cgroup CPU quota, or None if unlimited.

    A container's --cpus limit, miniwdl's --limit-cpu and Terra's per-VM quota all
    land here (cpu.max under cgroup v2, cpu.cfs_quota_us / cpu.cfs_period_us under v1)
    and NOT in the affinity mask: inside `docker run --cpus=8` on a 16-core host,
    sched_getaffinity still reports 16. Rounded down, floored at 1. Same reading as
    partition_data_by_chromosome._cgroup_cpu_quota.
    """

    try:
        with open(os.path.join(root, "cpu.max"), "rt") as fh:
            quota_s, period_s = fh.read().split()[:2]
        if quota_s != "max" and int(period_s) > 0:
            return max(1, int(quota_s) // int(period_s))
        return None
    except (OSError, ValueError):
        pass

    try:
        with open(os.path.join(root, "cpu", "cpu.cfs_quota_us"), "rt") as fh:
            quota = int(fh.read().strip())
        with open(os.path.join(root, "cpu", "cpu.cfs_period_us"), "rt") as fh:
            period = int(fh.read().strip())
        if quota > 0 and period > 0:
            return max(1, quota // period)
    except (OSError, ValueError):
        pass

    return None


def granted_cpus():
    """CPUs this process may run on AND is allowed to keep busy.

    The smaller of the affinity count (available_cpus: cpusets, taskset, Slurm) and
    the cgroup quota (cgroup_cpu_quota: docker --cpus, Terra), since either can be the
    binding limit.
    """

    quota = cgroup_cpu_quota()
    affinity = available_cpus()
    return min(affinity, quota) if quota is not None else affinity


def cgroup_memory_limit(root="/sys/fs/cgroup"):
    """Bytes this process's cgroup may use, or None if unlimited.

    A container's --memory, miniwdl's task memory and Terra's VM size land here
    (memory.max under cgroup v2, memory/memory.limit_in_bytes under v1) and are
    invisible to /proc/meminfo, which reports the host. v1 reports "unlimited" as a
    huge number, so anything at or above the host's MemTotal counts as no limit.
    """

    for path in (
        os.path.join(root, "memory.max"),
        os.path.join(root, "memory", "memory.limit_in_bytes"),
    ):
        try:
            with open(path, "rt") as fh:
                value = fh.read().strip()
        except OSError:
            continue
        if value == "max":
            return None
        try:
            limit = int(value)
        except ValueError:
            continue
        total = host_memory_total()
        if total is not None and limit >= total:
            return None
        return limit
    return None


def host_memory_total():
    """MemTotal from /proc/meminfo in bytes, or None where it cannot be read."""
    try:
        with open("/proc/meminfo", "rt") as fh:
            for line in fh:
                if line.startswith("MemTotal:"):
                    return int(line.split()[1]) * 1024
    except (OSError, ValueError, IndexError):
        pass
    return None


def granted_memory():
    """Bytes of memory this process is allowed: the cgroup limit if one is set,
    else the host's MemTotal; None if neither can be read."""
    limit = cgroup_memory_limit()
    return limit if limit is not None else host_memory_total()


def current_rss():
    """This process's resident memory in bytes (VmRSS), or None."""
    try:
        with open("/proc/self/status", "rt") as fh:
            for line in fh:
                if line.startswith("VmRSS:"):
                    return int(line.split()[1]) * 1024
    except (OSError, ValueError, IndexError):
        pass
    return None


# Canonical polyadenylation signal hexamers, in transcript sense.  These two account
# for the large majority of characterised human cleavage sites; the many
# single-substitution variants are deliberately excluded, so a positive call means the
# canonical signal rather than a permissive match.
POLYA_SIGNAL_HEXAMERS = ("AATAAA", "ATTAAA")

# Transcript-sense bounds of the EXTRACTED REGION, relative to the cleavage site.  A
# motif must fall entirely inside it, so a 6-mer in -40..-10 has first-base offsets of
# -40..-15.  Note that is NOT the same set as "every start 10 to 30 nt upstream".
#
# Deliberately broader than the textbook 10-30 nt spacing.  This is an ANNOTATION, and
# PAS_offset is emitted alongside the motif, so a scan that reports a motif at -38 loses
# nothing: a consumer wanting the canonical spacing filters on the offset.  Narrowing
# the scan instead would make an out-of-window motif indistinguishable from no motif at
# all, which is the one thing an annotation should not do.
#
# -40..-10 also matches the offline analysis these numbers are compared against,
# investigations/PIP_work/pip_profile.py, which extracts sense(pos, -40, -10) and
# substring-searches it.
#
# For scale, on 3,073 chr20 ref-free termini against 9,219 strand-matched random genomic
# positions, canonical first-base offsets are ~26-62x more frequent than background at
# -23..-17, ~5x by -15, and indistinguishable from background by -14 and beyond -41.
# That is an enrichment estimate against a random-position null, not a precision or
# recall measurement -- nothing here carries validated true-positive labels -- so it
# describes where signal concentrates, and does not by itself justify a narrower default.
POLYA_SIGNAL_WINDOW = (-40, -10)

_DNA_COMPLEMENT = {"A": "T", "T": "A", "C": "G", "G": "C"}


def _genomic_spelling_on_minus(motif):
    """How a transcript-sense motif is written in the reference on the minus strand.

    Scanning for this instead of reverse-complementing the extracted slice keeps the
    reference read-only and matches what looks_internally_primed does when it counts T
    rather than A on '-'.
    """
    return "".join(reversed([_DNA_COMPLEMENT[base] for base in motif]))


def find_polyA_signal(
    contig_seq_str,
    three_prime_pos,
    strand,
    window=POLYA_SIGNAL_WINDOW,
    hexamers=POLYA_SIGNAL_HEXAMERS,
):
    """Look for a canonical polyadenylation signal upstream of a 3' terminus.

    Returns (hexamer, offset) for the match closest to the site, or (None, None).
    `hexamer` is always reported in transcript sense, so a minus-strand hit reads
    AATAAA rather than its genomic spelling TTTATT.  `offset` is the signed distance
    from `three_prime_pos` to the hexamer's first base in transcript sense, so it is
    negative: -21 means the signal begins 21 nt upstream of the cleavage site.

    `window` bounds the extracted region and the hexamer must lie entirely within it,
    so a 6-mer in the default -40..-10 window has first-base offsets of -40..-15.

    This is evidence ABOUT a 3' end and is deliberately independent of
    `looks_internally_primed`, which interrogates the opposite side of the same site.
    A terminus can carry both -- a genuine signal upstream and an A-rich stretch
    downstream -- and the two belong in the output separately rather than collapsed
    into one verdict.

    `three_prime_pos` is the 1-based genomic coordinate of the 3'-most transcribed
    base: a transcript's rend on '+' and its lend on '-'.
    """

    if strand not in {"+", "-"}:
        raise ValueError("Strand must be '+' or '-'")

    lo, hi = window
    if lo > hi:
        raise ValueError("window must be (low, high) with low <= high")

    # The scan reads fixed-width k-mers and derives the containment bound from that one
    # width, so a mixed-width motif set would silently mis-place the shorter members.
    hexamers = tuple(hexamers)
    if not hexamers:
        raise ValueError("hexamers must be a non-empty sequence of motifs")
    widths = {len(motif) for motif in hexamers}
    if len(widths) != 1:
        raise ValueError(
            f"all motifs must share one length; got lengths {sorted(widths)}"
        )
    if any(set(motif) - set("ACGT") for motif in hexamers):
        raise ValueError("motifs must be uppercase and contain only A, C, G or T")

    if strand == "+":
        patterns = {motif: motif for motif in hexamers}
    else:
        patterns = {_genomic_spelling_on_minus(motif): motif for motif in hexamers}

    width = widths.pop()

    # Genomic span that can hold a hexamer whose transcript-sense first base falls in
    # [lo, hi].  On '+' that first base is the leftmost genomic base; on '-' it is the
    # rightmost, so the span shifts by the hexamer width.
    # Only fully contained hexamers count, so the first base can lie no later than
    # hi - width + 1 and the region needs no widening beyond the window itself.
    if strand == "+":
        start, end = three_prime_pos + lo, three_prime_pos + hi
    else:
        start, end = three_prime_pos - hi, three_prime_pos - lo

    start = max(1, start)
    end = min(len(contig_seq_str), end)
    if end - start + 1 < width:
        return (None, None)

    region = contig_seq_str[start - 1 : end].upper()

    best_hexamer, best_offset = None, None
    for i in range(0, len(region) - width + 1):
        hexamer = patterns.get(region[i : i + width])
        if hexamer is None:
            continue

        genomic_start = start + i
        if strand == "+":
            offset = genomic_start - three_prime_pos
        else:
            offset = three_prime_pos - (genomic_start + width - 1)

        # fully contained: both the first and last base inside the window
        if not (lo <= offset and offset + width - 1 <= hi):
            continue

        # closest to the site wins, i.e. the least negative offset
        if best_offset is None or offset > best_offset:
            best_hexamer, best_offset = hexamer, offset

    return (best_hexamer, best_offset)


def resolve_polyA_signal_settings(config=None):
    """Validate and normalise the PAS annotation settings from config.

    Returns (motifs, window) as a tuple of uppercase motifs and an (lo, hi) pair.
    Raises ValueError with a message naming the offending key, so a bad organism
    configuration fails at startup rather than part-way through a run.
    """

    if config is None:
        config = LRAA_Globals.config

    raw_motifs = config.get("polyA_signal_motifs", POLYA_SIGNAL_HEXAMERS)
    if isinstance(raw_motifs, str):
        raw_motifs = [token for token in re.split(r"[\s,]+", raw_motifs.strip()) if token]
    motifs = tuple(str(motif).strip().upper() for motif in raw_motifs)

    if not motifs:
        raise ValueError("polyA_signal_motifs must list at least one motif")
    widths = {len(motif) for motif in motifs}
    if len(widths) != 1:
        raise ValueError(
            "polyA_signal_motifs must all share one length, since the search derives "
            f"its containment bound from that length; got lengths {sorted(widths)} "
            f"for {list(motifs)}"
        )
    for motif in motifs:
        if set(motif) - set("ACGT"):
            raise ValueError(
                f"polyA_signal_motifs entry {motif!r} must contain only A, C, G or T"
            )

    raw_window = config.get("polyA_signal_window", POLYA_SIGNAL_WINDOW)
    if isinstance(raw_window, str):
        raw_window = [t for t in re.split(r"[\s,]+", raw_window.strip()) if t]
    try:
        window = tuple(int(bound) for bound in raw_window)
    except (TypeError, ValueError):
        raise ValueError(
            f"polyA_signal_window must be two integers; got {raw_window!r}"
        )
    if len(window) != 2:
        raise ValueError(
            f"polyA_signal_window must be exactly two integers (low, high); got {list(window)}"
        )
    lo, hi = window
    if lo > hi:
        raise ValueError(
            f"polyA_signal_window must be (low, high) with low <= high; got {list(window)}"
        )
    width = widths.pop()
    if hi - lo + 1 < width:
        raise ValueError(
            f"polyA_signal_window {list(window)} spans {hi - lo + 1} nt, too narrow to "
            f"contain a motif of length {width}"
        )

    return motifs, window


def intron_chain_from_simple_path(simple_path):
    """The intron nodes of a splice-graph path, in order.

    Introns are nodes of the gene's own graph, so identity of node sequence is identity
    of intron chain -- which makes a full-splice-match test an exact tuple comparison
    without resolving either side back to coordinates. Shared by the reporting paths
    and TranscriptFiltering so "FSM" means one thing: the read's intron chain is
    EXACTLY the isoform's, not a prefix, not a subset, not merely compatible.

    Only valid within a single gene's graph. Pretty_alignment.get_splice_hashcode
    carries the coordinate form where stability across graphs matters.
    """
    return tuple(node for node in simple_path if node.startswith("I:"))


def intron_chain_from_segments(segments):
    """The intron chain implied by a pretty alignment's exon segments.

    Gaps BETWEEN consecutive segments, as (start, end) inclusive coordinates. Valid
    because these are LRAA's own post-processed segments -- the same ones the splice
    graph is built from, with alignment noise already merged -- so a gap here is an
    intron rather than an indel artifact. Raw CIGAR gaps would need the small-gap merge
    applied first and must not be passed here.

    Returns () for a single-segment (monoexonic) alignment.
    """
    ordered = sorted(segments, key=lambda s: s[0])
    return tuple(
        (ordered[i - 1][1] + 1, ordered[i][0] - 1) for i in range(1, len(ordered))
    )


# A strand-split bam is a bam that HOLDS one orientation, and until it says so the
# only way to learn that is to find reads in it -- which fails on the case that
# matters, an orientation a slice genuinely has nothing for. A reader then cannot
# tell "this file is not about that strand" from "that strand is empty here", and
# anything deciding what to emit per orientation has to guess.
#
# So the splitter stamps it. An @CO line travels with the file through samtools cat
# (which copies BGZF blocks under the first part's header) and through any copy that
# preserves the header, and it costs one line.
STRAND_SPLIT_HEADER_PREFIX = "LRAA_strand_split:"


def strand_split_header_comment(contig_strand):
    """The @CO text stamped into a bam holding exactly one orientation."""

    if contig_strand not in ("+", "-"):
        raise ValueError(
            "a strand-split bam is stamped '+' or '-', not {!r}".format(contig_strand)
        )
    return STRAND_SPLIT_HEADER_PREFIX + contig_strand


def stamp_strand_split_header(template_header, contig_strand):
    """``template_header`` as a dict, with this orientation's @CO appended.

    Any stamp already present is replaced rather than accumulated, so re-splitting an
    already-split bam does not leave a file claiming both orientations.
    """

    header = dict(template_header)
    comments = [
        comment
        for comment in header.get("CO", [])
        if not str(comment).startswith(STRAND_SPLIT_HEADER_PREFIX)
    ]
    comments.append(strand_split_header_comment(contig_strand))
    header["CO"] = comments
    return header


def declared_strand_of_bam(bam_filename):
    """The orientation a bam declares it holds, or None if it makes no claim.

    None is the ordinary answer for every bam that did not come from the strand
    splitter, so a caller treats it as "no restriction" rather than as an error.
    Unreadable or headerless files answer None too: this informs an optimisation and
    a scope decision that both have a safe default, and refusing here would turn a
    stamp-reading convenience into a new way for a run to fail.
    """

    if not bam_filename:
        return None
    try:
        with pysam.AlignmentFile(bam_filename, "rb", check_sq=False) as reader:
            comments = reader.header.to_dict().get("CO", [])
    except Exception:
        return None
    declared = None
    for comment in comments:
        text = str(comment)
        if not text.startswith(STRAND_SPLIT_HEADER_PREFIX):
            continue
        value = text[len(STRAND_SPLIT_HEADER_PREFIX) :].strip()
        if value not in ("+", "-"):
            continue
        if declared is not None and declared != value:
            # Both orientations claimed. Refusing to pick is the point: acting on
            # either would silently drop half the reads of whichever is right.
            return None
        declared = value
    return declared
