#!/usr/bin/env python3
# encoding: utf-8

import sys, os, re
import time
import subprocess
import logging
import string
import pysam
import LRAA_Globals
import Util_funcs
from collections import defaultdict


logger = logging.getLogger(__name__)


def read_position_at(read, genome_pos):
    """The read base aligned to a genome position, both 1-based, or None when no base is
    (an intron, a deletion, or outside the alignment). As a lookup in
    read.get_aligned_pairs(matches_only=True), without listing every base of the read."""
    ref = read.reference_start + 1
    query = 1
    for code, length in read.cigartuples:
        if code in (0, 7, 8):  # M, =, X
            if genome_pos < ref:
                return None
            if genome_pos < ref + length:
                return query + genome_pos - ref
            ref += length
            query += length
        elif code in (2, 3):  # D, N
            ref += length
        elif code in (1, 4):  # I, S
            query += length
    return None


class Pretty_alignment:

    # Reduce per-instance memory by avoiding a dynamic __dict__
    __slots__ = (
        "_pysam_alignment",
        "_pretty_alignment_segments",
        "_read_type",
        "orig_left_soft_clipping",
        "orig_right_soft_clipping",
        "left_soft_clipping",
        "right_soft_clipping",
        "has_external_tail",
        "five_prime_G_run",
        "read_name",
        "strand",
        "_normalization_weight",
        "_splice_hashcode",
    )

    read_aln_gap_merge_int = LRAA_Globals.config["read_aln_gap_merge_int"]

    def __init__(self, pysam_alignment, pretty_alignment_segments):

        self._pysam_alignment = pysam_alignment
        self._pretty_alignment_segments = pretty_alignment_segments  # defined in Bam_alignment_extractor //TODO: move logic here.

        # if pysam_alignment.has_tag("RG") and pysam_alignment.get_tag("RG") == "PBLR":
        #    self._read_type = "PBLR"
        # else:
        #    self._read_type = "ILMN"
        self._read_type = "PacBio"

        # soft clipping before/after polyA trimming (store lengths only; sequences are transient)
        # - pre-trimming
        self.orig_left_soft_clipping = None
        self.orig_right_soft_clipping = None
        # - post-trimming
        self.left_soft_clipping = None
        self.right_soft_clipping = None
        # Whether the clip at the read's 3' end looks like a real polyA tail.
        # Recorded for filtering only; see _set_read_soft_clipping_info.
        self.has_external_tail = False
        # Length of the G run in the 5' clip touching the alignment (0 if unclipped,
        # None if the read has no sequence). The cap signature; see
        # prune_uncapped_alt_TSS in LRAA_Globals.
        self.five_prime_G_run = None

        self.read_name = None  # looked up when asked for, or by lighten()
        self.strand = self.get_strand(pysam_alignment)
        # Read now, not on demand: lighten() drops the pysam record long before
        # the splice graph tallies support, and a float per alignment is cheaper
        # to carry than the record it comes from.
        self._normalization_weight = (
            float(pysam_alignment.get_tag("XW"))
            if pysam_alignment.has_tag("XW")
            else 1.0
        )

        # computed on demand; see set_pretty_alignment_segments
        self._splice_hashcode = None

        self._set_read_soft_clipping_info(pysam_alignment)  # sets above

    def __repr__(self):
        return "({})".format(self.get_strand()) + str(self._pretty_alignment_segments)

    def lighten(self):
        self.get_read_name()
        self._pysam_alignment = None
        return self

    def get_read_name(self):
        if self.read_name is None and self._pysam_alignment is not None:
            self.read_name = Util_funcs.get_read_name_include_sc_encoding(
                self._pysam_alignment
            )
        return self.read_name

    def get_normalization_weight(self):
        """How many reads this one stands for after coverage normalization.

        The normalizer accepts a read with probability p that follows local
        depth and records 1/p. Summing these instead of counting reads recovers
        what an unnormalized bam would have shown. Reads from an unnormalized
        bam carry no tag and weigh 1.
        """
        # Alignment pickles are keyed on extraction parameters, not on code
        # version, so a cache predating this slot can still be loaded. Such a
        # cache was built from reads that carried no weight, which is 1.
        return getattr(self, "_normalization_weight", 1.0)

    def get_pretty_alignment_segments(self):
        return self._pretty_alignment_segments

    def set_pretty_alignment_segments(self, alignment_segments):
        self._pretty_alignment_segments = alignment_segments
        # prune_long_terminal_introns drops terminal introns from reads well after
        # construction, so a hash computed once at __init__ would describe a splice
        # pattern the read no longer has. Anything mutating segments must come
        # through here.
        self._splice_hashcode = None
        return

    def get_strand(self, pysam_alignment=None):

        if pysam_alignment is not None:
            # TRANSCRIBED strand (ts tag, fallback aligned flag) -- the strand the
            # read's transcript is on, which is what a read is assigned by. Not the
            # aligned flag: for unstranded cDNA those differ. is_reverse stays the
            # aligned orientation for sequence-frame logic elsewhere.
            return Util_funcs.transcribed_strand(pysam_alignment)

        assert self.strand is not None
        return self.strand

    def has_introns(self):
        return len(self.get_pretty_alignment_segments()) > 1

    def get_introns(self):
        intron_coordsets = list()
        exon_segments = self.get_pretty_alignment_segments()
        if len(exon_segments) > 1:
            exon_segments = sorted(exon_segments, key=lambda x: x[0])
            for i in range(1, len(exon_segments)):
                intron_lend = exon_segments[i - 1][1] + 1
                intron_rend = exon_segments[i][0] - 1
                assert intron_lend < intron_rend
                intron_coordsets.append((intron_lend, intron_rend))
        return intron_coordsets

    def get_introns_string(self, contig_acc):
        return "{}:({}){}".format(contig_acc, self.get_strand(), self.get_introns())

    def get_pretty_alignment_string(self, contig_acc):
        return "{}:({}){}".format(
            contig_acc, self.get_strand(), self.get_pretty_alignment_segments()
        )

    def get_alignment_span(self):
        lend = self._pretty_alignment_segments[0][0]
        rend = self._pretty_alignment_segments[-1][1]

        return (lend, rend)

    def get_splice_hashcode(self, contig_acc):
        """Stable identifier for this read's splice pattern.

        The same hash a transcript reports for the same intron chain, over the
        same string form, so a read and an isoform are a full splice match
        exactly when their hashcodes agree. Quantification already reports this
        for isoforms as splice_hashcode.

        Monoexonic alignments have no splice pattern and return None rather than
        the hash of an empty chain, which every monoexonic read would share.
        """
        if self._splice_hashcode is None:
            if not self.has_introns():
                return None
            self._splice_hashcode = Util_funcs.get_hash_code(
                self.get_introns_string(contig_acc)
            )

        return self._splice_hashcode

    def get_read_type(self):
        return self._read_type

    def _set_read_soft_clipping_info(self, pysam_alignment=None):

        if pysam_alignment is None:
            pysam_alignment = self._pysam_alignment

        # PolyA and untemplated-G sit at the TRANSCRIPT's 3'/5' ends. SAM stores
        # SEQ in the forward-genomic frame, so which soft clip (left vs right) and
        # base (A/T, G/C) carries the signal is fixed by the TRANSCRIBED strand,
        # not by how the read happened to align. Keying on transcribed_strand (ts
        # tag, fallback aligned flag) is identical to the aligned flag for stranded
        # data, and corrects antisense-sequenced reads of unstranded cDNA, whose
        # polyA/TSS the raw-flag branches otherwise looked for at the wrong end.
        # (The end/base reasoning in the comments below is unchanged; only the
        # predicate that selects it moves from the flag to the transcribed strand.)
        tx_forward = self.strand == "+"  # transcribed_strand, from __init__

        cigar_tuples = pysam_alignment.cigartuples

        S = 4  # soft clipping cigar code in pysam

        left_soft_clipping = cigar_tuples[0][1] if cigar_tuples[0][0] == S else 0
        self.orig_left_soft_clipping = left_soft_clipping

        right_soft_clipping = cigar_tuples[-1][1] if cigar_tuples[-1][0] == S else 0
        self.orig_right_soft_clipping = right_soft_clipping

        read_sequence = pysam_alignment.query_sequence
        # for the trace messages below only
        read_name = (
            self.get_read_name() if logger.isEnabledFor(LRAA_Globals.TRACE) else None
        )
        if read_sequence is None:
            logger.log(LRAA_Globals.TRACE, 
                "Read %s missing query sequence; skipping soft-clip sequence inspection",
                read_name,
            )
            self.left_soft_clipping = left_soft_clipping
            self.right_soft_clipping = right_soft_clipping
            self.has_external_tail = False
            return

        left_soft_clipped_seq = ""
        if left_soft_clipping > 0:
            left_soft_clipped_seq = read_sequence[0:left_soft_clipping]

        right_soft_clipped_seq = ""
        if right_soft_clipping > 0:
            right_soft_clipped_seq = read_sequence[(-1 * right_soft_clipping) :]

        ## deal with polyA
        min_PolyA_ident_length = LRAA_Globals.config["min_PolyA_ident_length"]

        ## external polyA tail, scored on the ALIGNMENT-PROXIMAL end of the clip
        #
        # An ONT cDNA soft clip is tail + adapter + barcode, so averaging A
        # content over the whole clip dilutes a genuine tail below any useful
        # threshold. Measured at 400 GENCODE 3' ends on SGNex MCF7 (44,605
        # reads): the whole-clip test below fires on 1.1% of reads where this
        # proximal window fires on 65.2%. The tail, when present, is the part of
        # the clip touching the alignment, so that is the part worth scoring.
        #
        # The windows are asymmetric because a reverse alignment stores the
        # reverse complement: the transcript 3' end is then the LEFT clip, and
        # its alignment-proximal end is that clip's tail, not its head. Scored
        # here, before the stripping below zeroes the lengths it depends on.
        #
        # Recorded, never acted on here. The stripping decisions keep their own
        # whole-clip test so that adding this slot moves no PolyA vertex and
        # leaves the assembly bit-identical.
        _tail_window = LRAA_Globals.config["polyA_tail_proximal_window"]
        _tail_min_frac = LRAA_Globals.config["min_proximal_tail_base_frac"]

        if tx_forward:
            if right_soft_clipping >= min_PolyA_ident_length:
                self.has_external_tail = (
                    Util_funcs.frac_base_composition(
                        right_soft_clipped_seq[:_tail_window], "A"
                    )
                    >= _tail_min_frac
                )
        else:
            if left_soft_clipping >= min_PolyA_ident_length:
                self.has_external_tail = (
                    Util_funcs.frac_base_composition(
                        left_soft_clipped_seq[-_tail_window:], "T"
                    )
                    >= _tail_min_frac
                )

        # Whether tail evidence is allowed to STRIP the clip, not merely be
        # recorded. This matters far more than it looks: a read may only define a
        # polyA site if its residual clip there is <= max_soft_clip_at_PolyA
        # (0 by default, Splice_graph.py:804). So an unstripped tail SILENCES the
        # very read that carries the evidence. Measured on MCF7 ONT chr1:1-4Mb,
        # of 1,729 reads carrying a genuine proximal tail only 27 (1.6%) were
        # permitted to contribute to a polyA site; the other 98.4% were
        # disqualified by their own tail. Scoring the strip on the proximal
        # window instead takes that from 1.1% to 50.7% of all reads.
        strip_on_proximal = LRAA_Globals.config["strip_polyA_on_proximal_window"]

        if tx_forward and right_soft_clipping >= min_PolyA_ident_length:
            whole_clip_polyA = (
                Util_funcs.frac_base_composition(right_soft_clipped_seq, "A")
                >= LRAA_Globals.config["min_soft_clip_PolyA_base_frac_for_conversion"]
            )
            if whole_clip_polyA or (strip_on_proximal and self.has_external_tail):
                right_soft_clipping = 0
                logger.log(LRAA_Globals.TRACE, "Stripped polyA from end of read {}".format(read_name))

        elif (not tx_forward) and left_soft_clipping >= min_PolyA_ident_length:
            whole_clip_polyT = (
                Util_funcs.frac_base_composition(left_soft_clipped_seq, "T")
                >= LRAA_Globals.config["min_soft_clip_PolyA_base_frac_for_conversion"]
            )
            if whole_clip_polyT or (strip_on_proximal and self.has_external_tail):
                left_soft_clipping = 0
                logger.log(LRAA_Globals.TRACE, 
                    "Stripped polyT from beginning of read {}".format(read_name)
                )

        ## deal with untemplated G's at the capped 5' end
        #
        # Reverse transcriptase adds a short run of non-genomic G's opposite the
        # cap during template switching, so the aligner clips them: they are the
        # positive signature of a genuine transcript start, not noise. Requiring
        # zero soft clipping to accept a TSS therefore discards precisely the
        # reads carrying that evidence and keeps the ones lacking it. Measured on
        # chr20, 83.8% of primary alignments are clipped at their 5' end; of
        # those the first clipped base is G in 99.9%, 96.5% are pure G runs of
        # three or fewer, and not one of 257,880 clipped bases matches the
        # reference beyond the alignment.
        #
        # Stripping the run mirrors what already happens for polyA at the other
        # end, and is narrower than tolerating N clipped bases of any kind: GG is
        # the library signature and passes, AT is a misalignment and does not.
        # Recorded before the stripping below zeroes the clip, whether or not the
        # read can define a TSS; Splice_graph decides that.
        if tx_forward:
            _clip5 = left_soft_clipped_seq.upper()
            self.five_prime_G_run = len(_clip5) - len(_clip5.rstrip("G"))
        else:
            _clip5 = right_soft_clipped_seq.upper()
            self.five_prime_G_run = len(_clip5) - len(_clip5.lstrip("C"))

        max_untemplated_G = LRAA_Globals.config["max_untemplated_G_at_TSS"]

        if max_untemplated_G > 0:
            # a reverse-strand alignment stores the reverse complement, so the
            # 5' G run sits at the right end as its complement
            if (
                tx_forward
                and 0 < left_soft_clipping <= max_untemplated_G
                and set(left_soft_clipped_seq.upper()) == {"G"}
            ):
                left_soft_clipping = 0
                logger.log(LRAA_Globals.TRACE, 
                    "Stripped untemplated G's from start of read {}".format(read_name)
                )

            elif (
                (not tx_forward)
                and 0 < right_soft_clipping <= max_untemplated_G
                and set(right_soft_clipped_seq.upper()) == {"C"}
            ):
                right_soft_clipping = 0
                logger.log(LRAA_Globals.TRACE, 
                    "Stripped untemplated G's from end of read {}".format(read_name)
                )

        # Second path: the untemplated G run at the ALIGNMENT-PROXIMAL end of a
        # long clip.
        #
        # The rule above requires the WHOLE clip to be a short pure G run, which
        # on ONT cDNA is almost never true: the clip is adapter + primer + the G
        # run, median 80 bp. Measured on SGNex MCF7 chr1/chr2/chr12, only 139 of
        # 470,290 reads (0.03%) clear it, and driving LRAA's own site caller with
        # those 139 calls ZERO TSS sites. infer_TSS is not weak on ONT, it is
        # inert.
        #
        # The fear that motivates max_soft_clip_at_TSS = 0 -- that clipped bases
        # are genuine transcript sequence and the alignment is truncated -- does
        # not arise here: the clip base touching the alignment matches the
        # reference in 1 read of 5,452 (0.018%), and two bases out it is 23.6%,
        # i.e. chance. Local alignment guarantees it; if the next base matched,
        # minimap2 would have extended.
        #
        # THREE is the template-switch signature, not a free constant: reverse
        # transcriptase adds three non-templated C's on reaching the cap and the
        # SQK-DCS109 / PCS109 strand-switching primer's GGG anneals to them. A
        # fourth G is the explainable variant rather than better evidence --
        # partial annealing, two primer G's on the three C's, leaving one C to
        # template an extra G. Read the threshold as "the primer's own G count",
        # not as the number 3; another kit needs another value.
        #
        # Between this and the whole-clip rule above the requirement is that the
        # clip be ACCOUNTED FOR: with the signature present the rest is adapter,
        # and without it the clip must be nothing but G's.
        #
        # The value trades recall against terminal-vertex precision. On MCF7
        # chr20 against FANTOM5 CAGE caps, >=3 calls 371 sites with 109 cap-backed
        # and >=4 calls 90 with 63 -- 46 more real starts recovered, 235 more
        # sites admitted without cap support. See LRAA_Globals for the full
        # comparison and the background rates.
        #
        # OR'd with the rule above, never replacing it: this test alone takes
        # BT474 PacBio from 1,493 TSS sites to 10.
        min_prox_G = LRAA_Globals.config["min_proximal_untemplated_G_at_TSS"]

        if min_prox_G > 0:
            # mirror of the polyA side: for a forward read the 5' end is the LEFT
            # clip and the bases touching the alignment are its TAIL; a reverse
            # alignment stores the reverse complement, so the 5' end is the RIGHT
            # clip and the proximal bases are its HEAD, as C
            if tx_forward and left_soft_clipping > 0:
                run = len(left_soft_clipped_seq.upper()) - len(
                    left_soft_clipped_seq.upper().rstrip("G")
                )
                if run >= min_prox_G:
                    left_soft_clipping = 0
                    logger.log(LRAA_Globals.TRACE, 
                        "Stripped proximal untemplated G run ({}) from start of read {}".format(
                            run, read_name
                        )
                    )

            elif (not tx_forward) and right_soft_clipping > 0:
                run = len(right_soft_clipped_seq.upper()) - len(
                    right_soft_clipped_seq.upper().lstrip("C")
                )
                if run >= min_prox_G:
                    right_soft_clipping = 0
                    logger.log(LRAA_Globals.TRACE, 
                        "Stripped proximal untemplated C run ({}) from end of read {}".format(
                            run, read_name
                        )
                    )

        # set obj vars (lengths only; do not store sequences to minimize memory)
        self.left_soft_clipping = left_soft_clipping
        self.right_soft_clipping = right_soft_clipping

    def get_five_prime_G_run(self):
        """G run in the 5' clip touching the alignment; None when not recorded
        (no sequence, or an alignment cache predating this slot)."""
        return getattr(self, "five_prime_G_run", None)

    def has_soft_clipping(self):

        assert self.left_soft_clipping is not None
        assert self.right_soft_clipping is not None

        if self.left_soft_clipping > 0 or self.right_soft_clipping > 0:
            return True
        else:
            return False

    def is_softclip_realign_candidate(self, min_len=None, max_len=None):
        """Return True if this alignment would be considered for soft-clip realignment.

        Uses post-trimming soft-clip lengths and configurable thresholds.
        """
        if min_len is None:
            min_len = LRAA_Globals.config["min_softclip_realign_test"]
        if max_len is None:
            max_len = LRAA_Globals.config["max_softclip_realign_test"]

        # Ensure values are present
        if self.left_soft_clipping is None or self.right_soft_clipping is None:
            return False
        left_ok = (
            self.left_soft_clipping > 0
            and self.left_soft_clipping >= min_len
            and self.left_soft_clipping <= max_len
        )
        right_ok = (
            self.right_soft_clipping > 0
            and self.right_soft_clipping >= min_len
            and self.right_soft_clipping <= max_len
        )
        return left_ok or right_ok


    def prune_long_terminal_introns_single(self, prefix=""):
        """Prune this alignment's over-long terminal introns. Returns True if trimmed.

        The per-alignment core of prune_long_terminal_introns, split out so a streaming
        pass can call it per read without the batch banner. `prefix` is empty by default
        precisely so the streaming caller emits nothing: at a billion reads a single INFO
        line per call is a billion lines of log.
        """
        alignment_segments = self.get_pretty_alignment_segments()
        intron_segments = self.get_introns()
        trimmed = False
        max_intron_length = LRAA_Globals.config["max_intron_length"]

        if len(intron_segments) > 0:
            leftmost_intron = intron_segments.pop(0)
            if leftmost_intron[1] - leftmost_intron[0] + 1 > max_intron_length:
                if prefix:
                    logger.info(
                        f"{prefix}-pruning long intron {leftmost_intron} from left of "
                        f"pretty alignment {self}"
                    )
                alignment_segments.pop(0)
                trimmed = True

        if len(intron_segments) > 0:
            rightmost_intron = intron_segments.pop()
            if rightmost_intron[1] - rightmost_intron[0] + 1 > max_intron_length:
                if prefix:
                    logger.info(
                        f"{prefix}-pruning long intron {rightmost_intron} from right of "
                        f"pretty alignment {self}"
                    )
                alignment_segments.pop()
                trimmed = True

        if trimmed:
            self.set_pretty_alignment_segments(alignment_segments)

        return trimmed
    @classmethod
    def prune_long_terminal_introns(cls, pretty_alignments, splice_graph):
        # Prefix logs with contig/strand when available via splice_graph
        try:
            ca = splice_graph.get_contig_acc() if splice_graph else None
            cs = splice_graph.get_contig_strand() if splice_graph else None
            prefix = f"[{ca}{cs}] " if ca and cs else ""
        except Exception:
            prefix = ""

        logger.info(f"{prefix}Removing long terminal introns from pretty alignments.")

        for pretty_alignment in pretty_alignments:

            alignment_segments = pretty_alignment.get_pretty_alignment_segments()
            intron_segments = pretty_alignment.get_introns()

            trimmed = False

            # examine left-most intron:
            if len(intron_segments) > 0:
                leftmost_intron = intron_segments.pop(0)
                leftmost_intron_len = leftmost_intron[1] - leftmost_intron[0] + 1
                if leftmost_intron_len > LRAA_Globals.config["max_intron_length"]:
                    logger.info(
                        f"{prefix}-pruning long intron {leftmost_intron} from left of pretty alignment {pretty_alignment}"
                    )
                    alignment_segments.pop(0)
                    trimmed = True

            # check right-most intron
            if len(intron_segments) > 0:
                rightmost_intron = intron_segments.pop()
                rightmost_intron_len = rightmost_intron[1] - rightmost_intron[0] + 1
                if rightmost_intron_len > LRAA_Globals.config["max_intron_length"]:
                    logger.info(
                        f"{prefix}-pruning long intron {rightmost_intron} from left of pretty alignment {pretty_alignment}"
                    )
                    alignment_segments.pop()
                    trimmed = True

            if trimmed is True:
                pretty_alignment.set_pretty_alignment_segments(alignment_segments)

        return

    @classmethod
    def try_correct_alignments(
        cls, pretty_alignments_list, splice_graph, contig_seq, quiet=False
    ):
        """Correct soft-clipped alignments against the graph's introns.

        `quiet` suppresses the banner, the progress bar and the completion summary. A
        streaming caller invokes this one alignment at a time, where the per-call banner
        and a freshly constructed tqdm would cost one log line and one progress object per
        candidate read -- tens of millions of each on a billion-read library. The
        correction itself is per-alignment and unaffected.
        """
        prefix = ""
        if not quiet:
            try:
                ca = splice_graph.get_contig_acc() if splice_graph else None
                cs = splice_graph.get_contig_strand() if splice_graph else None
                prefix = f"[{ca}{cs}] " if ca and cs else ""
            except Exception:
                prefix = ""
            logger.info(f"{prefix}Attempting to correct alignments at soft-clips")

        max_softclip_realign_test = LRAA_Globals.config["max_softclip_realign_test"]
        min_softclip_realign_test = LRAA_Globals.config["min_softclip_realign_test"]

        ##################
        # - more extreme verbose setting for debugging this method
        local_debug = False
        ##################

        total = len(pretty_alignments_list) if pretty_alignments_list is not None else 0
        # Optional progress bar via tqdm, imported lazily to avoid hard dependency
        tqdm_fn = None
        if (
            not quiet
            and os.environ.get("LRAA_PROGRESS_TQDM", "1") == "1"
            and total > 0
        ):
            try:
                from tqdm import tqdm as tqdm_fn  # type: ignore
            except Exception:
                tqdm_fn = None
        use_tqdm = tqdm_fn is not None
        LOG_EVERY = int(os.environ.get("LRAA_CORRECT_LOG_EVERY", "10000"))
        LOG_EVERY_SEC = float(os.environ.get("LRAA_CORRECT_LOG_EVERY_SEC", "10"))
        last_log_t = time.time()
        start_t = last_log_t
        processed = 0
        corrected = 0

        pbar = None
        if use_tqdm:
            try:
                pbar = tqdm_fn(total=total, desc="soft-clip correction", unit="read")
            except Exception:
                pbar = None
                use_tqdm = False

        def _update_progress():
            nonlocal last_log_t
            if quiet:
                return
            if use_tqdm and pbar is not None:
                pbar.update(1)
            else:
                if (
                    (processed % LOG_EVERY == 0)
                    or (time.time() - last_log_t) >= LOG_EVERY_SEC
                ):
                    logger.info(
                        f"progress try_correct_alignments: processed={processed}/{total}, corrected={corrected}"
                    )
                    last_log_t = time.time()

        for pretty_alignment in pretty_alignments_list:
            processed += 1

            if not pretty_alignment.has_soft_clipping():
                _update_progress()
                continue

            alignment_segments = pretty_alignment.get_pretty_alignment_segments()

            left_soft_clipping, right_soft_clipping = (
                pretty_alignment.left_soft_clipping,
                pretty_alignment.right_soft_clipping,
            )
            orig_left_soft_clipping, orig_right_soft_clipping = (
                pretty_alignment.orig_left_soft_clipping,
                pretty_alignment.orig_right_soft_clipping,
            )

            read = pretty_alignment._pysam_alignment

            read_sequence = read.query_sequence
            read_name = read.query_name
            if read_sequence is None:
                logger.debug(
                    "Read %s missing query sequence; skipping soft-clip realignment correction",
                    read_name,
                )
                _update_progress()
                continue

            read_adj_lend = orig_left_soft_clipping - left_soft_clipping + 1
            assert read_adj_lend >= 1
            read_adj_rend = (
                len(read_sequence) - orig_right_soft_clipping + right_soft_clipping
            )
            assert read_adj_rend <= len(read_sequence)

            ## examine left-side intron realignment

            # exons   <------------>           <--------------->
            #  read                        XXXXX||||||||||||||||
            # raligned         |||||            ||||||||||||||||

            if (
                left_soft_clipping > 0
                and left_soft_clipping <= max_softclip_realign_test
                and left_soft_clipping >= min_softclip_realign_test
            ):

                if local_debug:
                    print(
                        "evaluating left alignment correction for: {}".format(
                            pretty_alignment
                        )
                    )

                left_alignment_segment = alignment_segments[0]
                exon_seg_lend, exon_seg_rend = left_alignment_segment
                overlapping_introns = list()
                for overlapping_intron in splice_graph.get_overlapping_introns(
                    exon_seg_lend - 1, exon_seg_rend
                ):
                    intron_lend, intron_rend = overlapping_intron.get_coords()
                    if intron_rend + 1 >= exon_seg_lend and intron_rend < exon_seg_rend:
                        overlapping_introns.append(overlapping_intron)

                if local_debug:
                    print(
                        "Got left overlapping introns: {}".format(overlapping_introns)
                    )

                for left_overlapping_intron in overlapping_introns:
                    intron_lend, intron_rend = left_overlapping_intron.get_coords()

                    intron_adjacent_pos = intron_rend + 1
                    read_pos = read_position_at(read, intron_adjacent_pos)
                    if read_pos is None:
                        continue

                    read_rend = read_pos - 1
                    if read_rend - read_adj_lend + 1 <= max_softclip_realign_test:

                        left_read_seq = read_sequence[read_adj_lend - 1 : read_rend]

                        if local_debug:
                            print(
                                "Checking read realignment for {}".format(left_read_seq)
                            )

                        genomic_rend = intron_lend - 1
                        genomic_lend = genomic_rend - len(left_read_seq) + 1

                        genomic_substr = contig_seq[genomic_lend - 1 : genomic_rend]

                        if local_debug:
                            print(
                                "Comparing to genomic rend seq: {}".format(
                                    genomic_substr
                                )
                            )

                        if left_read_seq.upper() == genomic_substr.upper():

                            if local_debug:
                                print("\tLeft MATCH FOUND")
                            logger.debug(
                                "-left-side alignment correction for read {} repositioning sequence {}".format(
                                    read_name, genomic_substr
                                )
                            )
                            # do reassignment:
                            alignment_segments[0][0] = intron_rend + 1
                            alignment_segments.insert(0, [genomic_lend, genomic_rend])
                            corrected += 1
                            break

            # examine right-side intron realignment

            # exons    <------------>           <--------------->
            #  read    ||||||||||||||XXXXX
            # raligned ||||||||||||||           |||||

            if (
                right_soft_clipping > 0
                and right_soft_clipping <= max_softclip_realign_test
                and right_soft_clipping >= min_softclip_realign_test
            ):

                if local_debug:
                    print(
                        "evaluating right alignment correction for: {}".format(
                            pretty_alignment
                        )
                    )

                right_alignment_segment = alignment_segments[-1]
                exon_seg_lend, exon_seg_rend = right_alignment_segment
                overlapping_introns = list()
                for overlapping_intron in splice_graph.get_overlapping_introns(
                    exon_seg_lend, exon_seg_rend + 1
                ):
                    intron_lend, intron_rend = overlapping_intron.get_coords()
                    if intron_lend > exon_seg_lend and intron_lend <= exon_seg_rend + 1:
                        overlapping_introns.append(overlapping_intron)

                if local_debug:
                    print(
                        "Got right overlapping introns: {}".format(overlapping_introns)
                    )

                for right_overlapping_intron in overlapping_introns:
                    intron_lend, intron_rend = right_overlapping_intron.get_coords()
                    intron_adjacent_pos = intron_lend - 1
                    read_pos = read_position_at(read, intron_adjacent_pos)
                    if read_pos is None:
                        continue
                    read_lend = read_pos
                    if len(read_sequence) - read_lend + 1 <= max_softclip_realign_test:
                        right_read_seq = read_sequence[read_lend:read_adj_rend]
                        if local_debug:
                            print(
                                "Checking read realignment for {}".format(
                                    right_read_seq
                                )
                            )
                        genomic_lend = intron_rend + 1
                        genomic_rend = genomic_lend + len(right_read_seq) - 1
                        genomic_substr = contig_seq[genomic_lend - 1 : genomic_rend]
                        if local_debug:
                            print(
                                "Comparing to genomic rend seq: {}".format(
                                    genomic_substr
                                )
                            )
                        if right_read_seq.upper() == genomic_substr.upper():
                            if local_debug:
                                print("\tRight MATCH FOUND")
                            logger.debug(
                                "-right-side alignment correction for read {} repositioning sequence {}".format(
                                    read_name, genomic_substr
                                )
                            )
                            # do reassignment:
                            alignment_segments[-1][1] = intron_lend - 1
                            alignment_segments.append([genomic_lend, genomic_rend])
                            corrected += 1
                            break

            # progress update per iteration
            _update_progress()

        if pbar is not None:
            try:
                pbar.close()
            except Exception:
                pass

        if not quiet:
            logger.info(
                f"completed try_correct_alignments: processed={processed}, corrected={corrected}, sec={time.time()-start_t:.2f}"
            )
        return corrected

    def to_corrected_pysam_alignment(self, orig_alignment=None):
        """
        Convert corrected pretty alignment segments back to a pysam AlignmentSegment.
        
        This creates a new pysam record with updated CIGAR and position based on
        the corrected _pretty_alignment_segments. Preserves all other SAM fields
        from the original alignment.
        
        Args:
            orig_alignment: Original pysam.AlignmentSegment. If None, uses self._pysam_alignment
            
        Returns:
            pysam.AlignmentSegment with corrected CIGAR and position
            
        Raises:
            RuntimeError: If no pysam alignment is available
        """
        if orig_alignment is None:
            orig_alignment = self._pysam_alignment
            
        if orig_alignment is None:
            raise RuntimeError(
                "Cannot convert to pysam alignment: no original pysam record available. "
                "Pretty_alignment may have been lightened."
            )
        
        # Create new alignment by copying the original
        import copy
        corrected_aln = copy.deepcopy(orig_alignment)
        
        # Build new CIGAR from corrected segments, passing original read for validation
        new_cigar, new_pos = self._segments_to_cigar_and_pos(
            self._pretty_alignment_segments,
            orig_alignment
        )
        
        # Update alignment with corrected values
        corrected_aln.cigartuples = new_cigar
        corrected_aln.reference_start = new_pos
        
        return corrected_aln
    
    def _segments_to_cigar_and_pos(self, segments, orig_alignment=None):
        """
        Convert corrected alignment segments to CIGAR, preserving original CIGAR for unchanged regions.
        
        Correction extends alignment into previously soft-clipped regions. We detect which end
        was corrected (left/right/both) and:
          - Build new CIGAR for the corrected end (reduced clip + new match + new intron)
          - Preserve the original CIGAR for the unchanged middle section
        
        This ensures indels in the unchanged region are maintained.
        
        Args:
            segments: List of [lend, rend] genomic coordinate pairs (1-based, inclusive)
            orig_alignment: Original pysam alignment (required)
            
        Returns:
            tuple: (cigar_tuples, reference_start)
                cigar_tuples: List of (operation, length) tuples for pysam
                reference_start: 0-based reference start position
        """
        if not segments or len(segments) == 0:
            raise ValueError("Cannot create CIGAR from empty segments")
        
        if orig_alignment is None:
            raise ValueError("Original alignment required for CIGAR construction")
        
        # Original alignment range (1-based, inclusive)
        orig_ref_start_1based = orig_alignment.reference_start + 1
        orig_ref_end_1based = orig_alignment.reference_end  # reference_end is exclusive, so this becomes inclusive in 1-based
        
        # Corrected alignment range
        corrected_ref_start_1based = segments[0][0]
        corrected_ref_end_1based = segments[-1][1]
        
        # Detect which end was corrected
        left_corrected = (corrected_ref_start_1based < orig_ref_start_1based)
        right_corrected = (corrected_ref_end_1based > orig_ref_end_1based)
        
        cigar_tuples = []
        reference_start = corrected_ref_start_1based - 1  # 0-based for pysam
        
        #logger.debug(
        #    f"Building CIGAR for {orig_alignment.query_name}: "
        #    f"orig_range=[{orig_ref_start_1based}, {orig_ref_end_1based}], "
        #    f"corrected_range=[{corrected_ref_start_1based}, {corrected_ref_end_1based}], "
        #    f"left_corrected={left_corrected}, right_corrected={right_corrected}"
        #)
        
        if left_corrected:
            # Left end was corrected: first segment is new
            # Calculate new left soft clip
            new_exon_lend, new_exon_rend = segments[0]
            new_exon_len = new_exon_rend - new_exon_lend + 1
            new_left_clip = self.left_soft_clipping - new_exon_len
            
            if new_left_clip > 0:
                cigar_tuples.append((4, new_left_clip))  # Reduced soft clip
            
            # Match for the new exon
            cigar_tuples.append((0, new_exon_len))
            
            # Intron to the original alignment
            junction_lend, junction_rend = segments[1]
            intron_len = junction_lend - new_exon_rend - 1
            if intron_len > 0:
                cigar_tuples.append((3, intron_len))
            
            # Now extract original CIGAR starting from junction_lend
            # We need to find where in the original CIGAR this position appears
            orig_cigar = list(orig_alignment.cigartuples)
            orig_ref_pos = orig_alignment.reference_start + 1  # 1-based
            orig_cigar_idx = 0
            found_junction = False
            
            # Skip leading soft clip from original
            if orig_cigar[0][0] == 4:  # Soft clip
                orig_cigar_idx += 1
            
            # Find the position in original CIGAR that corresponds to junction_lend
            while orig_cigar_idx < len(orig_cigar) and not found_junction:
                op, length = orig_cigar[orig_cigar_idx]
                if op in (0, 7, 8):  # Match/equal/mismatch
                    if orig_ref_pos <= junction_lend <= orig_ref_pos + length - 1:
                        # Junction is within this match operation
                        # Skip the part before junction, keep the rest
                        offset = junction_lend - orig_ref_pos
                        if offset > 0:
                            # Part of this match is before the junction, skip it
                            remaining = length - offset
                            if remaining > 0:
                                cigar_tuples.append((op, remaining))
                        else:
                            cigar_tuples.append((op, length))
                        found_junction = True
                        orig_cigar_idx += 1
                    else:
                        orig_ref_pos += length
                        orig_cigar_idx += 1
                elif op == 2:  # Deletion
                    orig_ref_pos += length
                    if orig_ref_pos > junction_lend:
                        # Junction is within this deletion, keep part of it
                        kept_del = orig_ref_pos - junction_lend
                        if kept_del > 0:
                            cigar_tuples.append((op, kept_del))
                        found_junction = True
                    orig_cigar_idx += 1
                elif op == 3:  # Intron
                    orig_ref_pos += length
                    orig_cigar_idx += 1
                else:  # Insertion/clip - doesn't consume reference
                    cigar_tuples.append((op, length))
                    orig_cigar_idx += 1
            
            # Copy remaining original CIGAR operations (excluding trailing soft clip if right wasn't corrected)
            while orig_cigar_idx < len(orig_cigar):
                op, length = orig_cigar[orig_cigar_idx]
                if not right_corrected and op == 4 and orig_cigar_idx == len(orig_cigar) - 1:
                    # Keep trailing soft clip only if right wasn't corrected
                    cigar_tuples.append((op, length))
                elif op != 4 or orig_cigar_idx < len(orig_cigar) - 1:
                    # Not a trailing soft clip, or right was corrected
                    cigar_tuples.append((op, length))
                orig_cigar_idx += 1
            
        if right_corrected:
            # Right end was corrected: last segment is new
            if not left_corrected:
                # Start with original CIGAR
                orig_cigar = list(orig_alignment.cigartuples)
                # Find where the original alignment ends relative to the new junction
                junction_rend = segments[-2][1]  # End of second-to-last segment
                
                # Copy original CIGAR up to the junction point
                orig_ref_pos = orig_alignment.reference_start + 1
                for op, length in orig_cigar:
                    if op == 4 and len(cigar_tuples) == 0:
                        # Leading soft clip
                        cigar_tuples.append((op, length))
                    elif op in (0, 7, 8):  # Match
                        if orig_ref_pos + length - 1 <= junction_rend:
                            # Entirely before junction
                            cigar_tuples.append((op, length))
                            orig_ref_pos += length
                        else:
                            # Crosses or after junction
                            kept = max(0, junction_rend - orig_ref_pos + 1)
                            if kept > 0:
                                cigar_tuples.append((op, kept))
                            break
                    elif op == 2:  # Deletion
                        if orig_ref_pos + length - 1 <= junction_rend:
                            cigar_tuples.append((op, length))
                            orig_ref_pos += length
                        else:
                            kept = max(0, junction_rend - orig_ref_pos + 1)
                            if kept > 0:
                                cigar_tuples.append((op, kept))
                            break
                    elif op == 3:  # Intron
                        if orig_ref_pos + length - 1 <= junction_rend:
                            cigar_tuples.append((op, length))
                            orig_ref_pos += length
                        else:
                            break
                    elif op == 1:  # Insertion
                        cigar_tuples.append((op, length))
            
            # Add intron to new exon
            new_exon_lend, new_exon_rend = segments[-1]
            prev_exon_rend = segments[-2][1]
            intron_len = new_exon_lend - prev_exon_rend - 1
            if intron_len > 0:
                cigar_tuples.append((3, intron_len))
            
            # Match for new exon
            new_exon_len = new_exon_rend - new_exon_lend + 1
            cigar_tuples.append((0, new_exon_len))
            
            # New right soft clip
            new_right_clip = self.right_soft_clipping - new_exon_len
            if new_right_clip > 0:
                cigar_tuples.append((4, new_right_clip))
        
        elif not left_corrected:
            # No correction - just copy original CIGAR
            cigar_tuples = list(orig_alignment.cigartuples)
        
        return cigar_tuples, reference_start

    @classmethod
    def get_pretty_alignment(cls, pysam_read_alignment):

        alignment_segments = cls.read_to_pretty_alignment_segments(pysam_read_alignment)
        this_pretty_alignment = Pretty_alignment(
            pysam_read_alignment, alignment_segments
        )

        return this_pretty_alignment

    @classmethod
    def get_pretty_alignments(cls, read_alignments_list):
        """
        stores the pysam alignment record along with inferred transcript exon segments,
        where exon segments involve joining nearby alignment segments separated by short indels
        """

        pretty_alignments = [cls.get_pretty_alignment(x) for x in read_alignments_list]

        return pretty_alignments

    @classmethod
    def read_to_pretty_alignment_segments(cls, pysam_read_alignment):

        read_name = pysam_read_alignment.query_name

        aligned_pairs = cls.get_genome_alignment_blocks(pysam_read_alignment)

        # print(aligned_pairs)

        ## merge adjacent blocks within range.
        alignment_segments = list()
        alignment_segments.append(list(aligned_pairs.pop(0)))
        # block coordinates are zero-based, left inclusive, and right-end exclusive
        alignment_segments[0][
            0
        ] += (
            1  # adjust for zero-based.  note, end position doesn't need to be adjusted.
        )

        for aligned_pair in aligned_pairs:
            aligned_pair = list(aligned_pair)
            aligned_pair[0] += 1

            # extend earlier stored segment or append new one
            delta = aligned_pair[0] - alignment_segments[-1][1]
            # logger.debug("comparing {} to {}, delta: {}".format(alignment_segments[-1], aligned_pair, delta))
            if delta < Pretty_alignment.read_aln_gap_merge_int:
                # extend rather than append
                alignment_segments[-1][1] = aligned_pair[1]
            else:
                # append, as too far apart from prev
                alignment_segments.append(list(aligned_pair))


        if logger.isEnabledFor(LRAA_Globals.TRACE):
            logger.log(
                LRAA_Globals.TRACE,
                "read {} pretty alignment segments: {}".format(
                    read_name, alignment_segments
                ),
            )

        return alignment_segments

    @classmethod
    def get_genome_alignment_blocks(self, read):

        cigartuples = read.cigartuples

        """
        M       BAM_CMATCH      0
        I       BAM_CINS        1
        D       BAM_CDEL        2
        N       BAM_CREF_SKIP   3
        S       BAM_CSOFT_CLIP  4
        H       BAM_CHARD_CLIP  5
        P       BAM_CPAD        6
        =       BAM_CEQUAL      7
        X       BAM_CDIFF       8
        B       BAM_CBACK       9
        """

        read_name = read.query_name

        ref_start = read.reference_start
        read_start = 0

        prev_ref_start = ref_start
        prev_read_start = read_start

        genome_segments = []

        for cigartuple in cigartuples:
            code, val = cigartuple

            token = None

            if code in (0, 7, 8):
                token = "BAM_CMATCH"
                ref_start += val
                read_start += val
                prev_ref_start += 1
                prev_read_start += 1

            elif code == 1:
                token = "BAM_CINS"
                read_start += val
                prev_read_start += 1

            elif code == 2:
                token = "BAM_CDEL"
                ref_start += val
                prev_ref_start += 1

            elif code == 3:
                token = "BAM_CREF_SKIP"
                ref_start += val
                prev_ref_start += 1

            elif code == 4:
                token = "BAM_CSOFT_CLIP"
                read_start += val
                prev_read_start += 1

            elif code == 5:
                token = "BAM_CHARD_CLIP"
                read_start += val
                prev_read_start += 1

            else:
                raise RuntimeError("Not sure how to handle code {}".format(code))

            if token in ["BAM_CMATCH", "BAM_CDEL"]:
                genome_segments.append(
                    [prev_ref_start - 1, ref_start]
                )  # make zero-based left-inclusive right-exclusive for consistency w/ pysam blocks

            prev_read_start = read_start
            prev_ref_start = ref_start

        if logger.isEnabledFor(LRAA_Globals.TRACE):
            logger.log(
                LRAA_Globals.TRACE,
                "genome segments from read: {}: {}".format(read_name, genome_segments),
            )

        return genome_segments
