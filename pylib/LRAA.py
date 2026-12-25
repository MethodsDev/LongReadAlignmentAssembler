#!/usr/bin/env python
# encoding: utf-8

import sys, os, re
import bisect
import subprocess
import logging
import string
import pysam
from collections import defaultdict
import networkx as nx
import intervaltree as itree
from GenomeFeature import *
from MultiPath import MultiPath
from MultiPathCounter import MultiPathCounter
from LRAA_Globals import SPACER
import LRAA_Globals
from MultiPathGraph import MultiPathGraph
from Vertex import Vertex
from Transcript import Transcript
import Simple_path_utils
from Pretty_alignment import *
from Pretty_alignment_manager import Pretty_alignment_manager
from Scored_path import Scored_path
from shutil import rmtree
import time
import multiprocessing
import traceback
from MultiProcessManager import MultiProcessManager, ShardStore
import CpuBudget
from collections import defaultdict
import Util_funcs
import Simple_path_utils as SPU
from Quantify import Quantify

# Component workers are forked, and only forked: they read module state that the
# contig worker set at runtime (LRAA_Globals.config, DEBUG, LRAA_MODE,
# SYNTHETIC_READ_IDS, READ_WEIGHT_REGISTRY, the open read-tracking stores), which a
# fork inherits and a spawn or forkserver child re-imports as defaults. Asked for
# explicitly rather than taken from the platform default, which is spawn on macOS
# and becomes forkserver on Linux from Python 3.14. Off Linux there is no fork
# context and every component is assembled in-process.
COMPONENT_FORK_CONTEXT = (
    multiprocessing.get_context("fork") if sys.platform.startswith("linux") else None
)
import IsoformReadRescue
from IsoformReadRescue import rescue_unassigned_reads_to_transcriptome


logger = logging.getLogger(__name__)


## BIG TODO:// move functionality related to mapping features to the splicegraph to the actual splicegraph class instead of using all the wrapper functions herein.

ITER = 0

# Counts calls to reconstruct_isoforms within this process.  It appears in the
# shard directory name, which must record everything that determines the shards
# it holds: a worker reconstructs twice, once restricted to ME reads and once to
# SE, so a directory keyed on contig and strand alone would have the second round
# looking at the first round's files.
RECONSTRUCT_ROUND = 0


def _detach_rescued_reads_from_original_paths(
    mp_counter, rescued_mps, contig_acc=None, contig_strand=None
):
    """Leave each rescued read represented only by its rescued path.

    Rescue realigns a read against a target and projects the hit back to a graph path,
    but it does not detach the read from the path it already had. Left alone, one read
    supports two competing structures, and a path whose reads all moved elsewhere keeps
    their support: a read whose genome alignment misplaced a microexon would back both
    the misaligned path and the corrected one, at identical counts. Acceptance has
    already established the rescued alignment explains at least as much of the read, so
    the original attachment is the one to drop.
    """
    if not rescued_mps:
        return 0

    rescued_read_ids = set()
    keep_paths = set()
    for rescued_mp in rescued_mps:
        rescued_read_ids.update(rescued_mp.get_read_ids())
        keep_paths.add(rescued_mp.get_simple_path_tuple())

    detached = mp_counter.detach_reads_from_other_paths(rescued_read_ids, keep_paths)
    if detached:
        logger.info(
            "[%s%s] rescue: detached %d read attachments from superseded paths",
            contig_acc,
            contig_strand,
            detached,
        )
    return detached


def _path_selection_sort_key(scored_path):
    """Score first; an input-transcript template breaks a tie.

    A template contributes nothing to the score, so it cannot make an unsupported
    model selectable. It only settles which of two paths carrying the very same reads
    is taken, and there the annotated structure is the better answer: a read whose
    genome alignment misplaced a microexon supports both the path it was misaligned to
    and the annotated one it was rescued onto, at identical read counts.
    """
    try:
        has_template = bool(
            scored_path.get_all_represented_read_ids() & LRAA_Globals.SYNTHETIC_READ_IDS
        )
    except Exception:
        has_template = False
    return (scored_path.get_score(), has_template)


def terminal_boundary_coord(
    positions,
    side,
    exon_limit,
    method,
    percentile=90,
    min_reads=7,
    low_count_method=None,
):
    """Coordinate of an isoform end that has no TSS / PolyA site behind it.

    positions : read 5'-most (side "left") or 3'-most (side "right") genomic
                coordinates of the reads assigned to the isoform whose end falls
                inside the terminal exon.
    exon_limit: the terminal exon's outer edge (splice-graph extent). The result
                never lies beyond it, and it is returned when no rule applies.
    method    : terminal_boundary_method ("mean", "median", "quartile",
                "percentile", "extreme"). The first four need >= min_reads
                positions; "extreme" needs one.
    low_count_method: terminal_boundary_method_low_count. None keeps the exon
                edge below min_reads (the long-standing behaviour); "median" places
                the end at the median read end when 1 <= n < min_reads.
    """
    import statistics

    if side not in ("left", "right"):
        raise ValueError("side must be 'left' or 'right': {}".format(side))
    if low_count_method not in (None, "median"):
        raise ValueError(
            "terminal_boundary_method_low_count must be None or 'median': {}".format(
                low_count_method
            )
        )
    left = side == "left"
    n = len(positions)

    def clamp(v):
        return max(exon_limit, v) if left else min(exon_limit, v)

    if method == "mean" and n >= min_reads:
        return clamp(int(statistics.mean(positions)))
    if method == "median" and n >= min_reads:
        return clamp(int(statistics.median(positions)))
    if method == "quartile" and n >= min_reads:
        if n >= 2:
            q = int(statistics.quantiles(positions, n=4)[0 if left else 2])
        else:
            q = min(positions) if left else max(positions)
        return clamp(q)
    if method == "percentile" and n >= min_reads:
        # left uses the lower percentile (percentile=90 -> 10th), right the upper
        pct = (100 - percentile) if left else percentile
        if n >= 2:
            v = int(statistics.quantiles(sorted(positions), n=100)[int(pct) - 1])
        else:
            v = min(positions) if left else max(positions)
        return clamp(v)
    if method == "extreme" and n > 0:
        return clamp(min(positions) if left else max(positions))
    if (
        low_count_method == "median"
        and method in ("mean", "median", "quartile", "percentile")
        and 1 <= n < min_reads
    ):
        return clamp(int(statistics.median(positions)))
    return exon_limit


def read_start_vote(oriented, min_peak=2):
    """Most supported read start, or None when fewer than min_peak reads agree.

    oriented: read 5' positions in transcript orientation (smaller = upstream).
    Reads within +-2 bp of a position agree with it. Ties go to the position with more
    reads exactly on it, then to the more downstream position.
    """
    best = None
    for x in set(oriented):
        window = sum(1 for o in oriented if abs(o - x) <= 2)
        exact = sum(1 for o in oriented if o == x)
        key = (window, exact, x)
        if best is None or key > best:
            best = key
    if best is None or best[0] < max(2, min_peak):
        return None
    return best[2]


def own_vote_min_peak(n, min_peak_reads, min_peak_frac):
    """Reads a winning own_vote peak needs among n reads: min_peak_reads or min_peak_frac
    of n, whichever is fewer, and never fewer than 2. None for both keeps 2."""
    import math

    needed = []
    if min_peak_reads is not None:
        needed.append(min_peak_reads)
    if min_peak_frac is not None:
        needed.append(math.ceil(min_peak_frac * n))
    return max(2, min(needed)) if needed else 2


def _lower_percentile(oriented, q):
    """numpy percentile(method='lower') on transcript-oriented positions."""
    ordered = sorted(oriented)
    return ordered[int((len(ordered) - 1) * q / 100)]


TSS_END_RULES = (
    "low_outermost_own",
    "low_median_own",
    "low_vote",
    "vote",
    "outer30_vote",
    "own_vote",
)


def tss_end_by_rule(
    rule,
    positions,
    own_positions,
    side,
    exon_limit,
    fallback,
    min_reads=7,
    extend=False,
    min_peak_reads=None,
    min_peak_frac=None,
    shared_positions=None,
    tiered_min_reads=None,
    reference_ends=None,
):
    """Experimental placement of an unsupported TSS end (terminal_TSS_end_rule).

    positions    : read 5' coordinates of the assigned reads ending in the terminal exon.
    own_positions: the subset whose intron chain is the isoform's own.
    side         : "left" on the + strand, "right" on the - strand.
    fallback     : the coordinate the percentile / low-count rules gave; returned when
                   the rule does not apply or finds nothing.
    extend       : terminal_end_rule_extend. The chosen coordinate is not capped at
                   exon_limit, so a read-backed end may lie beyond the terminal exon.

    low_outermost_own: below min_reads, the outermost own read.
    low_median_own   : below min_reads, the median own read.
    low_vote         : below min_reads, read_start_vote of the assigned reads.
    vote             : read_start_vote of the assigned reads, at any read count.
    outer30_vote     : vote among the outermost 30% of reads, else the 20th percentile
                       of all reads, at any read count.
    own_vote         : vote among own reads, else the 20th percentile of own reads, at
                       any read count.

    own_vote only:
    min_peak_reads, min_peak_frac: a peak wins with at least own_vote_min_peak reads of
                   the reads voting (terminal_end_rule_own_vote_min_peak_*); None = 2.
    shared_positions: read 5' ends of every model sharing this end's first intron. When
                   the own reads give no peak, these vote (same peak size test, on their
                   number) before the 20th percentile of own reads is taken.
    tiered_min_reads: terminal_end_rule_own_vote_tiered. When neither vote finds a peak:
                   at least this many own reads -> the 20th percentile of own reads (as
                   without it); fewer -> the outermost own read 5' end (the longest read).
                   None = off. With q = 20 the percentile IS the outermost read for n <= 5,
                   so the tiers differ from the plain rule only at n = 6 (min_reads 7).
    reference_ends: terminal_end_rule_own_vote_tiered_reference_end. Annotated 5' ends of
                   the reference transcripts behind the model (ref-guided). Candidates in
                   the few-reads tier only: the outermost of own reads and these wins. They
                   do not count toward the read number and never vote or enter the
                   percentile.
    """
    import math
    import statistics

    if rule not in TSS_END_RULES:
        raise ValueError(
            "terminal_TSS_end_rule must be None or one of {}: {}".format(TSS_END_RULES, rule)
        )
    sgn = 1 if side == "left" else -1
    oriented = [sgn * p for p in positions]
    own = [sgn * p for p in own_positions]
    n = len(positions)
    chosen = None
    if rule == "low_outermost_own":
        if n < min_reads and own:
            chosen = min(own)
    elif rule == "low_median_own":
        if n < min_reads and own:
            chosen = int(statistics.median(own))
    elif rule == "low_vote":
        if n < min_reads:
            chosen = read_start_vote(oriented)
    elif rule == "vote":
        chosen = read_start_vote(oriented)
    elif rule == "outer30_vote":
        if oriented:
            outer = sorted(oriented)[: max(1, math.ceil(n * 0.3))]
            chosen = read_start_vote(outer)
            if chosen is None:
                chosen = _lower_percentile(oriented, 20)
    elif rule == "own_vote":
        if own:
            chosen = read_start_vote(
                own, own_vote_min_peak(len(own), min_peak_reads, min_peak_frac)
            )
            if chosen is None and shared_positions:
                shared = [sgn * p for p in shared_positions]
                chosen = read_start_vote(
                    shared, own_vote_min_peak(len(shared), min_peak_reads, min_peak_frac)
                )
            if chosen is None:
                if tiered_min_reads is not None and len(own) < tiered_min_reads:
                    candidates = list(own)
                    if reference_ends:
                        candidates.extend(sgn * p for p in reference_ends)
                    chosen = min(candidates)
                else:
                    chosen = _lower_percentile(own, 20)
    if chosen is None:
        return fallback
    coord = sgn * chosen
    if extend:
        return coord
    return max(exon_limit, coord) if side == "left" else min(exon_limit, coord)


def extension_lacks_peak(coord, exon_edge, read_ends, max_bp):
    """True when an extended end lies more than max_bp past the exon edge and fewer than
    two read ends fall within +-2 bp of it (the rule's percentile fallback, a lone read)."""
    return (
        abs(coord - exon_edge) > max_bp
        and sum(1 for r in read_ends if abs(r - coord) <= 2) < 2
    )


def own_chain_source_model_ends(transcript, own_chain=None):
    """Merge mode: (lend, rend) of the input models behind a merged isoform.

    One entry per input model, however many fake reads carry it: every model has the
    same k fake reads, so counted per read a single model would out-vote itself into a
    peak. own_chain (sorted intron tuples) limits this to the evidence multipaths with
    exactly that chain.
    """
    models = {}
    for mp in transcript.get_multipaths_evidence_assigned():
        if own_chain is not None and sorted(i.get_coords() for i in mp.get_introns()) != own_chain:
            continue
        for rn in mp.get_read_names():
            if not rn.startswith("fake_for_merge|") or "|span=" not in rn:
                continue
            fields = dict(tok.split("=", 1) for tok in rn.split("|")[1:] if "=" in tok)
            lend, rend = fields["span"].split("-")
            models[(fields["src"], fields["tid"])] = (int(lend), int(rend))
    return list(models.values())


def source_model_end_coords(transcript):
    """Merge mode: (lends, rends) of every input model behind a merged isoform, from the
    fake reads' names.
    """
    lends, rends = set(), set()
    for mp in transcript.get_multipaths_evidence_assigned():
        for rn in mp.get_read_names():
            if not rn.startswith("fake_for_merge|") or "|span=" not in rn:
                continue
            lend, rend = rn.split("|span=", 1)[1].split("|", 1)[0].split("-")
            lends.add(int(lend))
            rends.add(int(rend))
    return lends, rends


def site_end_supported(site, source_ends, window):
    """An end on `site` counts only if an input model ends within `window` of it. A source
    with that site ends on it (sites pool input ends within the window), so this covers
    the flagged sources too.
    """
    return any(abs(end - site) <= window for end in source_ends)


def collapse_identical_models(transcripts):
    """Keep the first of the models with identical exons; it takes over the others'
    evidence, so the merge's tracking file still lists their input models.
    """
    kept = dict()
    for transcript in transcripts:
        key = tuple(tuple(seg) for seg in transcript.get_exon_segments())
        if key in kept:
            kept[key].add_multipaths_evidence_assigned(
                transcript.get_multipaths_evidence_assigned()
            )
        else:
            kept[key] = transcript
    return list(kept.values())


def stop_end_at_site(end, new_end, site_positions):
    """new_end, or the first site met walking from end to new_end when one lies strictly
    between them. site_positions: sorted coordinates.
    """
    if new_end > end:
        i = bisect.bisect_right(site_positions, end)
        if i < len(site_positions) and site_positions[i] < new_end:
            return site_positions[i]
    elif new_end < end:
        i = bisect.bisect_left(site_positions, end) - 1
        if i >= 0 and site_positions[i] > new_end:
            return site_positions[i]
    return new_end


def revert_unmappable_extension(
    new_first_lend,
    new_last_rend,
    exon_edges,
    unextended,
    adjust_left,
    adjust_right,
    mappable,
    left_sites=(),
    right_sites=(),
):
    """terminal_end_rule_extend guard: (first_lend, last_rend) to apply to a model.

    An end moved past its terminal exon edge (exon_edges = (first_lend, last_rend)) can put
    the model onto exon segments its terminal exon has no edge to, or across a gap with no
    segment: the path then holds a SPACER and the remap drops the model. When
    mappable(lend, rend) is False for the proposed ends, the left extension goes back to
    the rule's in-exon coordinate (unextended[0], never past the edge) first; the right one
    follows only if the model is still unmappable. Ends that did not extend are kept.
    left_sites / right_sites: as in stop_end_at_site (merge_end_stop_at_called_site).
    """
    first_lend, last_rend = exon_edges
    unext_first, unext_last = unextended
    left_beyond = adjust_left and new_first_lend < first_lend
    right_beyond = adjust_right and new_last_rend > last_rend
    if not (left_beyond or right_beyond) or mappable(new_first_lend, new_last_rend):
        return new_first_lend, new_last_rend
    if left_beyond:
        new_first_lend = stop_end_at_site(first_lend, max(unext_first, first_lend), left_sites)
    if right_beyond and not mappable(new_first_lend, new_last_rend):
        new_last_rend = stop_end_at_site(last_rend, min(unext_last, last_rend), right_sites)
    return new_first_lend, new_last_rend


def terminal_low_count_methods(setting, strand):
    """(left, right) low_count_method for terminal_boundary_coord, from the
    terminal_boundary_method_low_count setting.

    None: neither end. "median": both ends. "median_5prime": only the transcript's
    5' end, which is the left end on '+' and the right end on '-'.
    """
    if setting in (None, "median"):
        return setting, setting
    if setting == "median_5prime":
        if strand == "+":
            return "median", None
        if strand == "-":
            return None, "median"
        raise ValueError("median_5prime needs a '+' or '-' strand: {}".format(strand))
    raise ValueError(
        "terminal_boundary_method_low_count must be None, 'median' or 'median_5prime': {}".format(
            setting
        )
    )


class LRAA:

    # Removed min_transcript_length as class variable - now referenced from LRAA_Globals.config at runtime
    min_mpgn_read_count = 1

    max_contained_to_be_a_pasa_vertex = 10

    def __init__(self, splice_graph, component_workers=0, core_lease=None):

        self._splice_graph = splice_graph
        self._boundary_sites_cache = None  # see _boundary_site_positions

        self._multipath_graph = None  # set under build_multipath_graph()
        self._mp_counter = None  # set under build_multipath_graph()

        self._contig_acc = None  # set under build_multipath_graph()
        self._contig_strand = None  # set under build_multipath_graph()
        self._restrict_splice_type = None  # set under build_multipath_graph()

        # CEILING on how many processes this instance may fork to assemble a large
        # multipath-graph component, and the shared lease it must draw them from. Nothing
        # is reserved: the actual grant is whatever the lease finds FREE at the moment an
        # eligible component appears, so it is zero while the unit queue is full and the
        # spare budget once the queue has drained -- which is the same moment a large
        # component is what bounds the node's latency.
        #
        # The ceiling used to be the native-tool thread count, so raising threads for BAM
        # I/O silently switched component multiprocessing on. Those are separate now.
        self._component_workers = component_workers
        self._core_lease = core_lease

        # Map read_name -> (lend, rend) genomic span of the chosen alignment for that read
        # Populated during _populate_read_multi_paths and used to refine transcript terminal bounds.
        self._read_name_to_span = dict()
        # ref-guided: annotated 5' end of each input reference transcript, by its
        # "reftranscript:<id>" read name (terminal_end_rule_own_vote_tiered_reference_end)
        self._reftranscript_5p_end = dict()
        # Map read_name -> genomic coord of that read's 3' terminus, present only
        # when its own soft clip there carried polyA tail evidence. Sparse by
        # design: absence means "no tail seen", not "not measured".
        self._read_name_to_tail_pos = dict()
        # Rescue candidates, kept split by WHY each read is a candidate rather than as
        # one flat set. The three reasons are gated at different places and answer
        # different questions -- low_perID reads never reached graph mapping at all,
        # while spacer and no-graph-path reads did and failed there -- and streaming
        # rescue has to reproduce this population category by category to be comparable
        # with this path. Storing the split costs nothing: the union is derived, so no
        # read name is held twice.
        self._failed_read_names_for_rescue_by_reason = defaultdict(set)

        return

    def get_failed_read_names_for_rescue(self):
        failed_read_names = set()
        for read_names in self._failed_read_names_for_rescue_by_reason.values():
            failed_read_names.update(read_names)
        return failed_read_names

    def get_failed_read_names_for_rescue_by_reason(self):
        return {
            reason: set(read_names)
            for reason, read_names in self._failed_read_names_for_rescue_by_reason.items()
        }

    def build_multipath_graph(
        self,
        contig_acc,
        contig_strand,
        contig_seq,
        bam_file,
        allow_spacers=False,
        input_transcripts=None,
        rescue_target_transcripts=None,
        restrict_splice_type=None,
        SE_read_encapsulation_mask=None,
        weight_reads=None,
    ):

        if SE_read_encapsulation_mask is not None and restrict_splice_type != "SE":
            raise RuntimeError(
                "Error, can only apply SE_read_encapsulation_mask when restricting to SE read alignments"
            )

        # Recorded for the shard directory name: it is what distinguishes the ME
        # reconstruction round from the SE round.
        self._restrict_splice_type = restrict_splice_type
        # Synthetic input-transcript reads are registered per graph; drop any from a
        # previously built graph so their IDs cannot suppress scoring here.
        LRAA_Globals.SYNTHETIC_READ_IDS.clear()

        # Ensure external read-tracking stores are initialized so MultiPath.get_read_names()
        # can stream names and debug/graph-building logic that depends on names/spans works in assembly mode too.
        try:
            import LRAA_Globals as LG
            if getattr(LG, "READ_NAME_STORE", None) is None or getattr(LG, "MP_READ_ID_STORE", None) is None:
                from ReadNameStore import ReadNameStore  # type: ignore
                from MpReadIdStore import MpReadIdStore  # type: ignore
                # Prefer structured temp under LRAA_TMP_DIR when available
                base_root = os.environ.get("LRAA_TMP_DIR", os.getcwd())
                base_dir = os.path.join(base_root, "__read_tracking")
                os.makedirs(base_dir, exist_ok=True)
                token = f"{contig_acc}.{contig_strand}"
                if getattr(LG, "READ_NAME_STORE", None) is None:
                    LG.READ_NAME_STORE = ReadNameStore(os.path.join(base_dir, f"read_names.{token}"))
                if getattr(LG, "MP_READ_ID_STORE", None) is None:
                    LG.MP_READ_ID_STORE = MpReadIdStore(os.path.join(base_dir, f"mp_reads.{token}"))
        except Exception:
            pass

        start_time = time.time()
        mp_counter = self._populate_read_multi_paths(
            contig_acc,
            contig_strand,
            contig_seq,
            bam_file,
            allow_spacers,
            restrict_splice_type,
            SE_read_encapsulation_mask,
            weight_reads=weight_reads,
        )
        self._mp_counter = mp_counter

        if rescue_target_transcripts is not None:
            self._augment_mp_counter_with_transcriptome_rescue(
                mp_counter,
                rescue_target_transcripts,
                contig_acc,
                contig_strand,
                contig_seq,
                bam_file,
            )

        if input_transcripts is not None:
            logger.info("[%s%s] -incorporating input transcripts into multpath graph", contig_acc, contig_strand)
            self._incorporate_transcripts_into_mp_counter(
                mp_counter, input_transcripts, bam_file
            )

        # Ensure any batched LMDB writes are visible before downstream phases that may read from stores
        try:
            import LRAA_Globals as LG
            for _store in (getattr(LG, "READ_NAME_STORE", None), getattr(LG, "MP_READ_ID_STORE", None)):
                if _store is not None and hasattr(_store, "flush"):
                    try:
                        _store.flush()
                    except Exception:
                        pass
        except Exception:
            pass

        multipath_graph = MultiPathGraph(
            mp_counter,
            self._splice_graph,
            contig_acc,
            contig_strand,
            LRAA.min_mpgn_read_count,
            allow_spacers,
            read_name_to_span=self._read_name_to_span,
        )
        self._multipath_graph = multipath_graph
        self._contig_acc = contig_acc
        self._contig_strand = contig_strand

        if LRAA_Globals.DEBUG:
            ## debugging info
            debug_multipath_graph_filename = "__multipath_graph.{}.{}.dat".format(
                contig_acc, contig_strand
            )
            logger.info("[%s%s] writing %s", contig_acc, contig_strand, debug_multipath_graph_filename)
            multipath_graph.describe_graph(debug_multipath_graph_filename)

        build_time = time.time() - start_time
        logger.info("[%s%s] -multipath graph building took %.1f seconds.", contig_acc, contig_strand, build_time)

        return mp_counter

    def _augment_mp_counter_with_transcriptome_rescue(
        self,
        mp_counter,
        rescue_target_transcripts,
        contig_acc,
        contig_strand,
        contig_seq,
        bam_file,
    ):

        if not LRAA_Globals.config.get(
            "rescue_unassigned_reads_via_transcriptome_alignment", False
        ):
            return

        if not rescue_target_transcripts or bam_file is None:
            return

        # Two candidate sources. Reads with no path through the splice graph are
        # unusable as they stand. Reads that have a path but match no target may still
        # be mis-mapped against the genome, as a read whose true structure includes a
        # microexon is: the aligner cannot place the tiny exon and emits an insertion
        # instead, so only realignment against the transcript recovers it. Whether a
        # rescue helps or harms is decided at acceptance, where an alignment explaining
        # less of the read than its genome alignment already does is declined.
        rescue_read_names = set(self.get_failed_read_names_for_rescue())
        num_failed_graph = len(rescue_read_names)

        q_probe = Quantify(
            False,
            0,
            quant_mode="draft",
        )
        for transcript in rescue_target_transcripts:
            transcript.init_quant_info()
        q_probe._assign_path_nodes_to_gene(rescue_target_transcripts)
        q_probe._assign_reads_to_transcripts(self._splice_graph, mp_counter)
        probe_names = set(q_probe.get_unassigned_read_names())
        num_probe_added = len(probe_names - rescue_read_names)
        rescue_read_names.update(probe_names)

        if not rescue_read_names:
            return

        logger.info(
            "[%s%s] early transcriptome rescue: retrying %d reads (%d with no graph path, %d unassigned to targets)",
            contig_acc,
            contig_strand,
            len(rescue_read_names),
            num_failed_graph,
            num_probe_added,
        )

        rescued_mps = rescue_unassigned_reads_to_transcriptome(
            self._splice_graph,
            rescue_target_transcripts,
            contig_seq,
            bam_file,
            contig_acc,
            self._splice_graph._region_lend,
            self._splice_graph._region_rend,
            rescue_read_names,
            read_path_mapper=self._map_read_to_graph,
        )

        for rescued_mp in rescued_mps:
            mp_counter.add(rescued_mp)

        _detach_rescued_reads_from_original_paths(
            mp_counter, rescued_mps, contig_acc, contig_strand
        )

    def reconstruct_isoforms(self, single_best_only=False):

        # define disjoint graph components.
        mpg = self._multipath_graph

        mpg_components = (
            mpg.define_disjoint_graph_components_via_shared_splice_graph_vertex()
        )

        num_mpg_components = len(mpg_components)

        logger.info("[%s%s] %d connected components identified", self._contig_acc, self._contig_strand, num_mpg_components)

        if LRAA_Globals.DEBUG:
            mpg.write_mp_graph_nodes_to_gtf("__mpgns.pre.gtf")

        min_transcript_length = LRAA_Globals.config["min_transcript_length"]
        mpg_components = mpg.remove_small_components(
            mpg_components, min_transcript_length
        )
        logger.info(
            "[%s%s] %d components surviving the min length %d criterion.",
            self._contig_acc,
            self._contig_strand,
            len(mpg_components),
            min_transcript_length,
        )

        if LRAA_Globals.DEBUG:
            mpg.write_mp_graph_nodes_to_gtf("__mpgns.post_length_filter.gtf")

        all_reconstructed_transcripts = list()

        # Component forking is DEMAND-DRIVEN. Eligibility by component size is a HINT, not
        # a gate on its own: forking a modest component costs nothing when the alternative
        # is idle cores, and it is refused outright when no core is free. So the manager
        # and its result transport are built only once BOTH an eligible component exists
        # and the lease actually hands over workers.
        min_component_size_for_spawn = LRAA_Globals.config[
            "min_mpgn_component_size_for_spawn"
        ]
        largest_component_size = max((len(c) for c in mpg_components), default=0)
        eligible_components = sum(
            1 for c in mpg_components if len(c) >= min_component_size_for_spawn
        )
        eligible_component_exists = eligible_components > 0

        component_workers_granted = 0
        release_component_workers = lambda: None
        if eligible_component_exists and COMPONENT_FORK_CONTEXT is not None:
            component_workers_granted, release_component_workers = (
                CpuBudget.component_worker_grant(
                    self._core_lease,
                    self._component_workers,
                    eligible_components,
                    log=lambda msg: logger.info(
                        "[%s%s] -%s", self._contig_acc, self._contig_strand, msg
                    ),
                )
            )
        USE_MULTIPROCESSOR = component_workers_granted > 1

        global RECONSTRUCT_ROUND
        RECONSTRUCT_ROUND += 1

        shard_store = None
        mpm = None
        if USE_MULTIPROCESSOR:
            logger.info(
                "[%s%s] -Component assembly granted %d worker(s) from free budget; largest component is %d mpgn nodes against a spawn hint of %d",
                self._contig_acc,
                self._contig_strand,
                component_workers_granted,
                largest_component_size,
                min_component_size_for_spawn,
            )
            # Workers publish each component's transcripts as their own file, renamed
            # into place, instead of putting them on a shared queue. The directory name
            # records what determines its contents: which contig and strand, which
            # splice-type and reconstruction round, and which process opened it.
            shard_store = ShardStore.create(
                "{}.{}.{}.round{}.pid{}".format(
                    self._contig_acc,
                    "fwd" if self._contig_strand == "+" else "rev",
                    self._restrict_splice_type or "all",
                    RECONSTRUCT_ROUND,
                    os.getpid(),
                )
            )
            logger.info(
                "[%s%s] -component results are published as shards under %s",
                self._contig_acc,
                self._contig_strand,
                shard_store.directory,
            )
            # The granted workers are the pool width AND the permits held from the core
            # lease: every component worker is charged to the budget for its lifetime.
            mpm = MultiProcessManager(component_workers_granted, shard_store)
        elif eligible_component_exists and COMPONENT_FORK_CONTEXT is None:
            logger.info(
                "[%s%s] -An eligible component exists (largest %d mpgn nodes, hint %d) but component workers are forked only on Linux; assembling every component in-process",
                self._contig_acc,
                self._contig_strand,
                largest_component_size,
                min_component_size_for_spawn,
            )
        elif eligible_component_exists:
            logger.info(
                "[%s%s] -An eligible component exists (largest %d mpgn nodes, hint %d) but no core is free to fork onto; assembling every component in-process",
                self._contig_acc,
                self._contig_strand,
                largest_component_size,
                min_component_size_for_spawn,
            )
        else:
            logger.info(
                "[%s%s] -No component reaches the spawn hint of %d (largest is %d); assembling every component in-process",
                self._contig_acc,
                self._contig_strand,
                min_component_size_for_spawn,
                largest_component_size,
            )

        def get_mpgn_list_coord_span(mpgn_list):

            coords = list()
            for mpgn in mpgn_list:
                mpgn_coords = mpgn.get_coords()
                coords.extend(mpgn_coords)

            coords = sorted(coords)

            return coords[0], coords[-1]

        mpg_component_debug_dir = "__mpg_components"
        if LRAA_Globals.DEBUG:
            if not os.path.exists(mpg_component_debug_dir):
                os.makedirs(mpg_component_debug_dir)

        def write_mpg_component_debug_file(mpgn_list, filename):
            logger.debug("-writing mpgn description file: {}".format(filename))
            with open(filename, "a") as ofh:
                for mpgn in mpgn_list:
                    print(str(mpgn), file=ofh)

        # Component results are keyed by component_counter and flattened in that
        # order at the end, rather than appended as they are collected.
        # Components at or above min_mpgn_component_size_for_spawn are
        # reconstructed in forked workers and are collected in completion order,
        # interleaved with the smaller components handled in-process; appending in
        # completion order made the transcript list, and therefore every
        # order-sensitive stage downstream of it, a function of worker scheduling.
        component_results = list()
        component_counter = 0
        num_failures = 0
        try:
            for mpg_component in mpg_components:

                mpg_component_size = len(mpg_component)

                component_counter += 1
                coord_span = get_mpgn_list_coord_span(mpg_component)
                logger.info(
                    "[%s%s] LRAA - assembly of component %d size %d region: %s%s:%d-%d",
                    self._contig_acc,
                    self._contig_strand,
                    component_counter,
                    mpg_component_size,
                    self._contig_acc,
                    self._contig_strand,
                    coord_span[0],
                    coord_span[1],
                )

                mpg_token = "{}{}:{}-{}".format(
                    self._contig_acc, self._contig_strand, coord_span[0], coord_span[1]
                )
                if LRAA_Globals.DEBUG:
                    mpgn_description_filename = "{}/{}.mpgns.txt".format(
                        mpg_component_debug_dir, mpg_token
                    )
                    write_mpg_component_debug_file(mpg_component, mpgn_description_filename)

                if (
                    USE_MULTIPROCESSOR
                    and mpg_component_size >= min_component_size_for_spawn
                ):
                    p = COMPONENT_FORK_CONTEXT.Process(
                        target=self._reconstruct_isoforms_single_component,
                        name=mpg_token,
                        args=(
                            shard_store,
                            mpg_component,
                            component_counter,
                            mpg_token,
                            single_best_only,
                        ),
                    )

                    # component_counter is this unit's id: the worker publishes
                    # unit.<component_counter>.done and the manager keys, orders
                    # and audits the results by it.
                    mpm.launch_process(p, unit_id=component_counter)

                else:

                    try:

                        # run directly, not through multiprocessing
                        reconstructed_transcripts = (
                            self._reconstruct_isoforms_single_component(
                                None,
                                mpg_component,
                                component_counter,
                                mpg_token,
                                single_best_only,
                            )
                        )
                        component_results.append(
                            (component_counter, reconstructed_transcripts)
                        )

                    except KeyboardInterrupt:
                        if mpm is not None:
                            try:
                                mpm.terminate_all_processes()
                                mpm.wait_for_remaining_processes()
                            except Exception:
                                pass
                        raise
                    except Exception as e:
                        if mpm is not None:
                            try:
                                mpm.terminate_all_processes()
                                mpm.wait_for_remaining_processes()
                            except Exception:
                                pass
                        raise (e)

                fraction_jobs_complete = component_counter / num_mpg_components
                logger.info(
                    "[%s%s] progress monitor: %.2f%% of components processed.",
                    self._contig_acc,
                    self._contig_strand,
                    fraction_jobs_complete * 100,
                )

                if USE_MULTIPROCESSOR:
                    component_results.extend(mpm.retrieve_unit_results(clear=True))

            if USE_MULTIPROCESSOR and mpm is not None:
                logger.info(
                    "[%s%s] WAITING ON REMAINING MULTIPROCESSING JOBS",
                    self._contig_acc,
                    self._contig_strand,
                )
                # The drain sits INSIDE this handler deliberately.
                # wait_for_remaining_processes is where the shard accounting is enforced,
                # and it RAISES WorkUnitAccountingError when a unit exited 0 without
                # publishing. Draining after the handler -- which is where it sat before
                # the two changes met -- would let that raise skip the release and leak
                # the grant for the rest of the run. Pinned by
                # test_a_core_lease_permit_is_released_when_the_shard_accounting_raises,
                # which reports 2 free permits of 4 if this call moves back out.
                num_failures = mpm.wait_for_remaining_processes()
                logger.info(
                    "[%s%s] %s",
                    self._contig_acc,
                    self._contig_strand,
                    mpm.summarize_status(),
                )
                component_results.extend(mpm.retrieve_unit_results(clear=True))
                # Workers are joined, so the grant is spent whether or not any of them failed.
                release_component_workers()
        except BaseException:
            # Ensure all spawned component workers are pruned before bubbling up, and the
            # granted cores return to the lease. A permit leaked on abnormal termination
            # silently shrinks the node's capacity for the rest of the run.
            if mpm is not None:
                try:
                    logger.error("[%s%s] assembly aborted: terminating component workers and waiting for exit", self._contig_acc, self._contig_strand)
                    mpm.terminate_all_processes()
                    mpm.wait_for_remaining_processes()
                except Exception:
                    pass
            release_component_workers()
            raise

        if USE_MULTIPROCESSOR and mpm is not None:
            if num_failures:
                # The shard directory is deliberately left in place: it sits with
                # the failing worker's stderr log, and any .tmp still in it names
                # the unit that was killed while writing.
                raise RuntimeError(
                    "Error, {} component failures encountered".format(num_failures)
                )
            shard_store.discard()

        # The grant is temporary: these cores go back to the lease the moment component
        # assembly is done with them, so a later unit -- or a later component in this one --
        # can be granted them in turn.
        release_component_workers()

        # component_counter is assigned in mpg_components order, which is itself
        # coordinate/id-stabilised, so this restores a scheduling-independent
        # transcript order for both the forked and the in-process branch.
        component_results.sort(key=lambda pair: pair[0])
        all_reconstructed_transcripts = [
            transcript
            for _counter, transcripts in component_results
            for transcript in transcripts
        ]

        logger.info(
            "[%s%s] Finished round of isoform reconstruction",
            self._contig_acc,
            self._contig_strand,
        )

        return all_reconstructed_transcripts

    def prune_ref_transcripts_as_evidence(self, transcripts):
        for transcript in transcripts:
            transcript.prune_reftranscript_as_evidence()

    ##################
    ## Private methods
    ##################

    @staticmethod
    def _summarize_unrepresented_mpgns(mpgns):
        """Split unrepresented graph nodes by whether any real read supports them.

        Returns (template_only, nodes_with_reads, real_reads). A node supported only by
        the synthetic read injected for an input transcript has no observation behind it
        and is expected to go unrepresented; real reads left unrepresented are a loss.
        """
        synthetic_ids = LRAA_Globals.SYNTHETIC_READ_IDS
        template_only = 0
        nodes_with_reads = 0
        real_reads = 0
        for mpgn in mpgns:
            try:
                num_real = len(set(mpgn.get_read_ids()) - synthetic_ids)
            except Exception:
                num_real = 0
            if num_real == 0:
                template_only += 1
            else:
                nodes_with_reads += 1
                real_reads += num_real
        return template_only, nodes_with_reads, real_reads

    def _reconstruct_isoforms_single_component(
        self,
        shard_store,
        mpg_component,
        component_counter,
        mpg_token,
        single_best_only=False,
    ):

        start_time = time.time()

        contig_acc = self._splice_graph.get_contig_acc()
        contig_strand = self._splice_graph.get_contig_strand()

        # ME and SE reconstruction run on separate MultiPathGraph objects, each
        # numbering its components from 1, so the component counter alone is not
        # unique across the pair: 90 of 1441 ids collided on chr21 c3(+), and a
        # colliding pair shared the minted GENE id too. Reclustering renames every
        # draft over a partition before anything keys on these ids, so the collision
        # had no downstream consequence -- but it made __init_clusters.tsv unusable
        # as a join key. The splice-type label disambiguates at the point of minting.
        # Empty for the combined pass (restrict_splice_type None), whose ids are
        # therefore unchanged.
        splice_type_label = self._restrict_splice_type or ""

        using_multiprocessing = shard_store is not None
        component_size = len(mpg_component)
        logger.info(
            "[%s%s] ISOFORM RECONSTRUCTION. multiprocessing[%s] %s component_size: %d",
            contig_acc,
            contig_strand,
            str(using_multiprocessing),
            mpg_token,
            component_size,
        )

        gene_id_use = ":".join(
            [
                "g",
                contig_acc,
                contig_strand,
                "comp-" + splice_type_label + str(component_counter),
            ]
        )

        ## exclude those mpgn's that are contained by many transcripts to reduce the trellis size.
        contained_mpg_counter = defaultdict(int)
        for mpgn in mpg_component:
            for mpgn_contained in mpgn.get_containments():
                contained_mpg_counter[mpgn_contained] += 1

        mpg_components_for_trellis = list()

        for mpgn in mpg_component:
            if contained_mpg_counter[mpgn] <= LRAA.max_contained_to_be_a_pasa_vertex:
                mpg_components_for_trellis.append(mpgn)

        mpg_component = mpg_components_for_trellis  # replace for trellis building
        logger.info("[%s%s] -num vertices for trellis: %d", contig_acc, contig_strand, len(mpg_component))

        MIN_SCORE = LRAA_Globals.config["min_path_score"]

        best_transcript_paths = list()

        paths_seen = set()

        def reinit_weights(mpgn_list):
            for mpgn in mpgn_list:
                mpgn.set_reweighted_flag(False)
            return

        round_iter = 0

        mpgns_require_representation = set(mpg_component)

        ###################
        ## Building trellis
        pasa_vertices = self._build_trellis(mpg_component, mpg_token)
        ###################

        if logger.getEffectiveLevel() == logging.DEBUG:  ## for debugging info only
            if round_iter == 1:
                for pasa_vertex in pasa_vertices:
                    logger.debug(pasa_vertex.describe_pasa_vertex())

            self._write_all_scored_paths_to_file(
                component_counter, round_iter, mpg_token, pasa_vertices
            )

        all_scored_paths = self._retrieve_all_scored_paths(pasa_vertices)

        all_scored_paths = sorted(all_scored_paths, key=_path_selection_sort_key)

        all_represented_read_ids = set()

        while len(mpgns_require_representation) > 0 and len(all_scored_paths) > 0:

            round_iter += 1

            # progress logging for large components during isoform reconstruction
            _iso_prog_interval = float(LRAA_Globals.config.get("iso_recon_progress_interval_sec", 0) or 0)
            _iso_prog_every_n = int(LRAA_Globals.config.get("iso_recon_progress_every_n", 0) or 0)
            if round_iter == 1:
                _iso_last_log_t = time.time()
            else:
                try:
                    _iso_last_log_t
                except NameError:
                    _iso_last_log_t = time.time()
            if _iso_prog_interval > 0 or _iso_prog_every_n > 0:
                do_log = False
                now_t = time.time()
                if _iso_prog_every_n > 0 and (round_iter % _iso_prog_every_n == 0):
                    do_log = True
                if _iso_prog_interval > 0 and (now_t - _iso_last_log_t) >= _iso_prog_interval:
                    do_log = True
                if do_log:
                    try:
                        remaining_paths = len(all_scored_paths)
                        logger.info(
                            f"[{contig_acc}{contig_strand}] [iso-recon] component={component_counter} rounds={round_iter} remaining_paths={remaining_paths} represented_mpgn={len(best_transcript_paths)} unrepresented={len(mpgns_require_representation)}"
                        )
                    except Exception:
                        pass
                    _iso_last_log_t = now_t

            # reinit_weights(mpg_component)
            top_scored_path = all_scored_paths.pop()
            assert type(top_scored_path) == Scored_path

            if top_scored_path.get_score() < MIN_SCORE:
                break

            mpgns_represented = top_scored_path.get_all_represented_mpgns(
                additional_mpgns_to_check=mpgns_require_representation
            )

            found_prev_unrepresented_mpgn = False
            for mpgn_represented in mpgns_represented:
                if mpgn_represented in mpgns_require_representation:
                    found_prev_unrepresented_mpgn = True
                    mpgns_require_representation.remove(mpgn_represented)

            if found_prev_unrepresented_mpgn:
                logger.debug(
                    "Retrieved best (Score={})  transcript path for mpg {} : {}".format(
                        top_scored_path.get_score(), mpg_token, top_scored_path
                    )
                )
                if LRAA_Globals.DEBUG:
                    self._write_best_score_path_info_to_file(
                        top_scored_path, round_iter, mpg_token
                    )

                best_transcript_paths.append(top_scored_path)

                all_represented_read_ids.update(
                    top_scored_path.get_all_represented_read_ids()
                )

                # adjust weights
                # self._decrement_transcript_path_vertices(top_scored_path, pasa_vertices)

                for path in all_scored_paths:
                    path.rescore(all_represented_read_ids)

                # reprioritize
                all_scored_paths = sorted(
                    all_scored_paths, key=_path_selection_sort_key
                )

        # Path extraction stops when the best remaining path falls below min_path_score,
        # which can leave graph nodes unrepresented. A node whose only support is the
        # synthetic read for an input transcript is expected to be left behind: nothing
        # observed it. A node carrying real reads is a genuine loss -- those reads
        # described a structure that no reported transcript covers -- so report it.
        if mpgns_require_representation:
            template_only, nodes_with_reads, unexplained_reads = (
                self._summarize_unrepresented_mpgns(mpgns_require_representation)
            )
            logger.info(
                "[%s%s] %s: %d graph nodes unrepresented after %d rounds (%d supported only by input-transcript templates, %d carrying %d real reads)",
                contig_acc,
                contig_strand,
                mpg_token,
                len(mpgns_require_representation),
                round_iter,
                template_only,
                nodes_with_reads,
                unexplained_reads,
            )
            if unexplained_reads > 0:
                logger.warning(
                    "[%s%s] %s: %d read(s) across %d graph nodes are not represented by any reported transcript; their structures fell below min_path_score during path extraction",
                    contig_acc,
                    contig_strand,
                    mpg_token,
                    unexplained_reads,
                    nodes_with_reads,
                )

        # from the best transcript paths, reconstruct the actual transcripts themselves:

        self._validate_pairwise_incompatibilities(best_transcript_paths)

        transcripts = list()

        transcript_counter = 0

        for transcript_path in best_transcript_paths:
            assert type(transcript_path) == Scored_path

            transcript_counter += 1

            transcript_obj = transcript_path.toTranscript()
            transcript_obj.set_gene_id(gene_id_use)

            transcript_id_use = ":".join(
                [
                    "t",
                    contig_acc,
                    contig_strand,
                    "comp-" + splice_type_label + str(component_counter),
                    "iso-" + str(transcript_counter),
                ]
            )
            transcript_obj.set_transcript_id(transcript_id_use)

            if transcript_obj is not None:
                transcripts.append(transcript_obj)
                logger.debug("-assembled: {}".format(str(transcript_obj)))

        logger.info(
            "[%s%s] -reconstructed %d transcripts from component %d",
            contig_acc,
            contig_strand,
            len(transcripts),
            component_counter,
        )

        ###################
        #
        #  Adjust UTRs based on contained path nodes
        #
        #

        logger.info(
            f"[{contig_acc}{contig_strand}] Adjusting terminal coordinates for {len(transcripts)} transcripts "
            f"using method: {LRAA_Globals.config.get('terminal_boundary_method', 'mean')}"
        )

        shared_first_intron_reads = {}

        def _tss_first_intron(transcript):
            introns = sorted(tuple(i) for i in transcript.get_introns())
            if not introns:
                return None
            return (transcript.get_strand(), introns[0] if transcript.get_strand() == "+" else introns[-1])

        def _adjust_transcript_terminals_from_reads(transcript):
            # Gather all read names that supported this transcript
            read_names = set()
            for mp in transcript.get_multipaths_evidence_assigned():
                read_names.update(mp.get_read_names())

            # Collect spans for reads we have recorded; exclude reference/fake reads
            spans = []
            for rn in read_names:
                if rn.startswith("reftranscript:") or rn.startswith("fake_for_merge"):
                    continue
                if rn in self._read_name_to_span:
                    spans.append(self._read_name_to_span[rn])

            # Merge: no reads, so one end per input model stands in for them. These stay
            # local: a name in _read_name_to_span would set a graph node's read span
            # (MultiPathGraph), which a merge has no business doing.
            ends_from_sources = LRAA_Globals.LRAA_MODE == "MERGE" and LRAA_Globals.config.get(
                "merge_end_rule_from_sources", False
            )
            if ends_from_sources:
                spans = own_chain_source_model_ends(transcript)

            # Reads with this isoform's own intron chain (terminal_TSS_end_rule only).
            tss_end_rule = LRAA_Globals.config.get("terminal_TSS_end_rule", None)
            polyA_end_rule = LRAA_Globals.config.get("terminal_PolyA_end_rule", None)
            own_spans = []
            own_ref_names = []  # reftranscript reads with the model's own chain
            if tss_end_rule is not None or polyA_end_rule is not None:
                own_chain = sorted(tuple(i) for i in transcript.get_introns())
                # The evidence multipath of an assembled model is its merged path carrying
                # every represented read, so the chain test below passes for all of them
                # (partial reads, reads of contained sibling structures).
                for mp in transcript.get_multipaths_evidence_assigned():
                    if sorted(i.get_coords() for i in mp.get_introns()) != own_chain:
                        continue
                    for rn in mp.get_read_names():
                        if rn.startswith("reftranscript:"):
                            own_ref_names.append(rn)
                            continue
                        if rn.startswith("fake_for_merge"):
                            continue
                        if rn in self._read_name_to_span:
                            own_spans.append(self._read_name_to_span[rn])
                if ends_from_sources:
                    own_spans = own_chain_source_model_ends(transcript, own_chain)

            logger.info(f"DEBUG_TEST: Processing {transcript.get_transcript_id()}, found {len(read_names)} reads, {len(spans)} spans")

            if not spans and not own_spans:
                logger.info(f"  No spans found for {transcript.get_transcript_id()}, returning without adjustment")
                return  # nothing to adjust

            exons = transcript.get_exon_segments()
            if not exons:
                return

            # Define terminal exon bounds using the transcript’s own exon coords
            # (instead of splice-graph node bounds which can be narrower/shifted).
            first_lend, first_rend = exons[0]
            last_lend, last_rend = exons[-1]
            first_exon_bounds = [first_lend, first_rend]
            last_exon_bounds = [last_lend, last_rend]

            # Filter reads by terminal exon overlap - only consider reads terminating in terminal exons
            left_terminal_spans = []   # reads with 5' end in first exon
            right_terminal_spans = []  # reads with 3' end in last exon

            first_exon_lend, first_exon_rend = first_exon_bounds
            last_exon_lend, last_exon_rend = last_exon_bounds

            for span_lend, span_rend in spans:
                # Check if read's 5' end is in first exon
                if span_lend is not None and first_exon_lend <= span_lend <= first_exon_rend:
                    left_terminal_spans.append(span_lend)

                # Check if read's 3' end is in last exon
                if span_rend is not None and last_exon_lend <= span_rend <= last_exon_rend:
                    right_terminal_spans.append(span_rend)

            # Calculate boundaries using configured method
            boundary_method = LRAA_Globals.config.get("terminal_boundary_method", "mean")
            min_reads_threshold = LRAA_Globals.config.get("min_reads_for_terminal_adjustment", 7)
            exon_left_limit = first_exon_bounds[0]
            exon_right_limit = last_exon_bounds[1]

            # Debug logging
            logger.debug(
                f"Terminal adjustment for {transcript.get_transcript_id()}: "
                f"method={boundary_method}, min_reads={min_reads_threshold}, "
                f"left_terminal_spans={len(left_terminal_spans)}, "
                f"right_terminal_spans={len(right_terminal_spans)}, "
                f"first_exon_bounds={first_exon_bounds}, "
                f"last_exon_bounds={last_exon_bounds}"
            )
            if left_terminal_spans:
                import statistics
                logger.debug(
                    f"  Left spans: min={min(left_terminal_spans)}, "
                    f"Q1={int(statistics.quantiles(left_terminal_spans, n=4)[0]) if len(left_terminal_spans) >= 2 else min(left_terminal_spans)}, "
                    f"mean={int(statistics.mean(left_terminal_spans))}, "
                    f"median={int(statistics.median(left_terminal_spans))}, "
                    f"max={max(left_terminal_spans)}"
                )
            if right_terminal_spans:
                import statistics
                logger.debug(
                    f"  Right spans: min={min(right_terminal_spans)}, "
                    f"mean={int(statistics.mean(right_terminal_spans))}, "
                    f"median={int(statistics.median(right_terminal_spans))}, "
                    f"Q3={int(statistics.quantiles(right_terminal_spans, n=4)[2]) if len(right_terminal_spans) >= 2 else max(right_terminal_spans)}, "
                    f"max={max(right_terminal_spans)}"
                )

            low_count_left, low_count_right = terminal_low_count_methods(
                LRAA_Globals.config.get("terminal_boundary_method_low_count", None),
                transcript.get_strand(),
            )
            percentile_value = LRAA_Globals.config.get("terminal_boundary_percentile", 90)
            # terminal_boundary_percentile_TSS replaces it at the transcript's 5' end only.
            percentile_TSS = LRAA_Globals.config.get("terminal_boundary_percentile_TSS", None)
            if percentile_TSS is None:
                percentile_TSS = percentile_value
            tss_is_left = transcript.get_strand() == "+"
            # terminal_end_rule_extend: own reads ending in OR beyond the terminal exon
            # count, and the rule's coordinate is not capped at the exon edge.
            extend_ends = bool(LRAA_Globals.config.get("terminal_end_rule_extend", False))
            own_left = [
                l
                for l, _ in own_spans
                if l is not None
                and l <= first_exon_rend
                and (extend_ends or l >= first_exon_lend)
            ]
            own_right = [
                r
                for _, r in own_spans
                if r is not None
                and r >= last_exon_lend
                and (extend_ends or r <= last_exon_rend)
            ]
            candidate_first_lend = terminal_boundary_coord(
                left_terminal_spans,
                "left",
                exon_left_limit,
                boundary_method,
                percentile=percentile_TSS if tss_is_left else percentile_value,
                min_reads=min_reads_threshold,
                low_count_method=low_count_left,
            )
            candidate_last_rend = terminal_boundary_coord(
                right_terminal_spans,
                "right",
                exon_right_limit,
                boundary_method,
                percentile=percentile_value if tss_is_left else percentile_TSS,
                min_reads=min_reads_threshold,
                low_count_method=low_count_right,
            )
            # Per end: the rule's coordinate within the exon (unextended_*) and, with
            # terminal_end_rule_extend, the extended one. The extended model is checked
            # for a spacer-free path in the graph below before it is applied.
            left_rule = tss_end_rule if tss_is_left else polyA_end_rule
            right_rule = polyA_end_rule if tss_is_left else tss_end_rule
            # own_vote at the TSS end (not in a merge, where one end per input model votes):
            # a minimum peak size, and the reads of models sharing the first intron as the
            # fallback vote.
            tss_vote_kw = {}
            if LRAA_Globals.LRAA_MODE != "MERGE":
                tss_vote_kw = dict(
                    min_peak_reads=LRAA_Globals.config.get(
                        "terminal_end_rule_own_vote_min_peak_reads", None
                    ),
                    min_peak_frac=LRAA_Globals.config.get(
                        "terminal_end_rule_own_vote_min_peak_frac", None
                    ),
                )
            shared_tss = []
            shared_key = _tss_first_intron(transcript) if shared_first_intron_reads else None
            if shared_key in shared_first_intron_reads:
                for rn in shared_first_intron_reads[shared_key]:
                    if rn.startswith("reftranscript:") or rn.startswith("fake_for_merge"):
                        continue
                    span = self._read_name_to_span.get(rn)
                    if span is None:
                        continue
                    if tss_is_left:
                        p = span[0]
                        if p is not None and p <= first_exon_rend and (extend_ends or p >= first_exon_lend):
                            shared_tss.append(p)
                    else:
                        p = span[1]
                        if p is not None and p >= last_exon_lend and (extend_ends or p <= last_exon_rend):
                            shared_tss.append(p)
            # terminal_end_rule_own_vote_tiered: when no vote finds a peak, fewer than
            # tiered_min_reads own reads take the outermost own read (the longest), not the
            # 20th percentile. Also in a merge (one end per input model). With
            # terminal_end_rule_own_vote_tiered_reference_end, a reference transcript with the
            # model's own chain offers its annotated 5' end as a candidate in that tier.
            if tss_end_rule == "own_vote" and LRAA_Globals.config.get(
                "terminal_end_rule_own_vote_tiered", False
            ):
                tier_kw = dict(
                    tiered_min_reads=LRAA_Globals.config.get(
                        "terminal_end_rule_own_vote_tiered_min_reads", 7
                    )
                )
                if LRAA_Globals.config.get(
                    "terminal_end_rule_own_vote_tiered_reference_end", False
                ):
                    ref_ends = [
                        self._reftranscript_5p_end[rn]
                        for rn in set(own_ref_names)
                        if rn in self._reftranscript_5p_end
                    ]
                    # only ends in (or beyond) the model's 5' terminal exon
                    ref_ends = [
                        p
                        for p in ref_ends
                        if (p <= first_exon_rend if tss_is_left else p >= last_exon_lend)
                    ]
                    if ref_ends:
                        tier_kw["reference_ends"] = ref_ends
                tss_vote_kw = dict(tss_vote_kw, **tier_kw)
            left_kw = dict(tss_vote_kw) if tss_is_left else {}
            right_kw = {} if tss_is_left else dict(tss_vote_kw)

            def _in_exon(kw, lo, hi):
                # shared reads for the un-extended call: those within the terminal exon
                if not shared_tss or not kw:
                    return kw
                return dict(kw, shared_positions=[p for p in shared_tss if lo <= p <= hi])

            def _all(kw):
                if not shared_tss or not kw:
                    return kw
                return dict(kw, shared_positions=shared_tss)
            unextended_first_lend, unextended_last_rend = candidate_first_lend, candidate_last_rend
            if left_rule is not None:
                own_left_in = [l for l in own_left if l >= first_exon_lend]
                unextended_first_lend = tss_end_by_rule(
                    left_rule, left_terminal_spans, own_left_in, "left", exon_left_limit,
                    candidate_first_lend, min_reads_threshold, extend=False,
                    **_in_exon(left_kw, first_exon_lend, first_exon_rend),
                )
                candidate_first_lend = (
                    tss_end_by_rule(
                        left_rule, left_terminal_spans, own_left, "left", exon_left_limit,
                        candidate_first_lend, min_reads_threshold, extend=True,
                        **_all(left_kw),
                    )
                    if extend_ends
                    else unextended_first_lend
                )
            if right_rule is not None:
                # Same rule mirrored: "outer" is the 3'-most side of the reads.
                own_right_in = [r for r in own_right if r <= last_exon_rend]
                unextended_last_rend = tss_end_by_rule(
                    right_rule, right_terminal_spans, own_right_in, "right", exon_right_limit,
                    candidate_last_rend, min_reads_threshold, extend=False,
                    **_in_exon(right_kw, last_exon_lend, last_exon_rend),
                )
                candidate_last_rend = (
                    tss_end_by_rule(
                        right_rule, right_terminal_spans, own_right, "right", exon_right_limit,
                        candidate_last_rend, min_reads_threshold, extend=True,
                        **_all(right_kw),
                    )
                    if extend_ends
                    else unextended_last_rend
                )

            # terminal_end_rule_extend_unvoted_max: a long extension needs a read peak.
            # Not in a merge: there the evidence is one end per input model, each already
            # its own run's placement, and a single source reaching past the merged exon's
            # edge is no lone read (TIGD7: an input model's 5' exon 42995-43431 came out of
            # the merge assembly as 42995-43212 and was held there by the cap).
            unvoted_max = LRAA_Globals.config.get("terminal_end_rule_extend_unvoted_max", None)
            if extend_ends and unvoted_max is not None and LRAA_Globals.LRAA_MODE != "MERGE":
                if left_rule is not None and extension_lacks_peak(
                    candidate_first_lend, first_lend, own_left, unvoted_max
                ):
                    candidate_first_lend = unextended_first_lend
                if right_rule is not None and extension_lacks_peak(
                    candidate_last_rend, last_rend, own_right, unvoted_max
                ):
                    candidate_last_rend = unextended_last_rend

            # Only adjust ends lacking explicit annotation: TSS and PolyA
            has_TSS = transcript.has_TSS()
            has_PolyA = transcript.has_PolyA()
            strand = transcript.get_strand()

            # Map which side to adjust depending on strand
            # left boundary: '+' => TSS, '-' => PolyA
            # right boundary: '+' => PolyA, '-' => TSS
            adjust_left = (strand == "+" and not has_TSS) or (strand == "-" and not has_PolyA)
            adjust_right = (strand == "+" and not has_PolyA) or (strand == "-" and not has_TSS)

            logger.info(
                f"  {transcript.get_transcript_id()}: strand={strand}, TSS={has_TSS}, PolyA={has_PolyA}, "
                f"adjust_L={adjust_left}, adjust_R={adjust_right}, "
                f"left_spans={len(left_terminal_spans)}, right_spans={len(right_terminal_spans)}"
            )

            # Debug logging
            logger.debug(
                f"  Transcript {transcript.get_transcript_id()}: "
                f"strand={strand}, has_TSS={has_TSS}, has_PolyA={has_PolyA}, "
                f"adjust_left={adjust_left}, adjust_right={adjust_right}"
            )
            logger.debug(
                f"  Current coords: first=[{first_lend}, {first_rend}], last=[{last_lend}, {last_rend}]"
            )
            logger.debug(
                f"  Candidate coords: first_lend={candidate_first_lend}, last_rend={candidate_last_rend}"
            )

            new_first_lend = candidate_first_lend if adjust_left else first_lend
            new_last_rend = candidate_last_rend if adjust_right else last_rend

            # Merge: no adjustment carries an end past a called site. Crossing one left
            # an unflagged model beside the site-anchored one; stopping on the site lets
            # the final re-path give it that call.
            stop_at_site = LRAA_Globals.LRAA_MODE == "MERGE" and LRAA_Globals.config.get(
                "merge_end_stop_at_called_site", False
            )
            left_sites, right_sites = [], []
            if stop_at_site:
                TSS_sites, PolyA_sites = self._boundary_site_positions()
                left_sites = TSS_sites if tss_is_left else PolyA_sites
                right_sites = PolyA_sites if tss_is_left else TSS_sites
                if self._site_support_required():
                    # Stopping on a site no source reaches would make an unsupported end.
                    left_ends, right_ends = source_model_end_coords(transcript)
                    TSS_window, PolyA_window = self._alt_site_windows()
                    left_window = TSS_window if tss_is_left else PolyA_window
                    right_window = PolyA_window if tss_is_left else TSS_window
                    left_sites = [
                        s for s in left_sites if site_end_supported(s, left_ends, left_window)
                    ]
                    right_sites = [
                        s for s in right_sites if site_end_supported(s, right_ends, right_window)
                    ]
                new_first_lend = stop_end_at_site(first_lend, new_first_lend, left_sites)
                new_last_rend = stop_end_at_site(last_rend, new_last_rend, right_sites)

            if extend_ends:
                # An end moved past the terminal exon can put the model onto exon
                # segments its terminal exon is not connected to, or across a gap with
                # no segment at all: the remap that follows the adjustment then finds
                # a SPACER in the path and drops the model (MEASURED: 261 of 5,776
                # BT474 chr19 models, 642 of 6,813 HG002). Such an end falls back to
                # the rule's coordinate within the exon.
                def _mappable(lend, rend):
                    test = [list(seg) for seg in exons]
                    test[0][0] = lend
                    test[-1][1] = rend
                    path = self._map_read_to_graph(
                        test,
                        refine_TSS_simple_path=True,
                        refine_PolyA_simple_path=True,
                        full_window_boundary_trim=self._full_window_trim_enabled(),
                    )
                    return path is not None and SPACER not in path

                kept_first, kept_last = new_first_lend, new_last_rend
                new_first_lend, new_last_rend = revert_unmappable_extension(
                    new_first_lend,
                    new_last_rend,
                    (first_lend, last_rend),
                    (unextended_first_lend, unextended_last_rend),
                    adjust_left,
                    adjust_right,
                    _mappable,
                    left_sites,
                    right_sites,
                )
                if (new_first_lend, new_last_rend) != (kept_first, kept_last):
                    logger.info(
                        f"  EXTENSION_REVERTED {transcript.get_transcript_id()}: "
                        f"[{kept_first}-{kept_last}] has no spacer-free path; using [{new_first_lend}-{new_last_rend}]"
                    )

            # Sanity: ensure we don't invert exons
            if new_first_lend > first_rend or new_last_rend < last_lend:
                logger.debug(
                    f"  SKIPPED adjustment - would invert exon: "
                    f"new_first_lend={new_first_lend} > first_rend={first_rend} or "
                    f"new_last_rend={new_last_rend} < last_lend={last_lend}"
                )
                return

            if new_first_lend != first_lend or new_last_rend != last_rend:
                # Apply updates
                exons[0] = [new_first_lend, first_rend]
                exons[-1] = [last_lend, new_last_rend]

                # Write back into transcript and update transcript bounds and cDNA length
                transcript._exon_segments = exons
                transcript._lend = exons[0][0]
                transcript._rend = exons[-1][1]
                transcript._cdna_len = sum(seg[1] - seg[0] + 1 for seg in exons)

                logger.info(
                    f"  ADJUSTED {transcript.get_transcript_id()}: "
                    f"first [{first_lend}-{first_rend}]->[{new_first_lend}-{first_rend}], "
                    f"last [{last_lend}-{last_rend}]->[{last_lend}-{new_last_rend}]"
                )
                logger.debug(
                    f"  APPLIED adjustment: "
                    f"first exon: [{first_lend}, {first_rend}] -> [{new_first_lend}, {first_rend}], "
                    f"last exon: [{last_lend}, {last_rend}] -> [{last_lend}, {new_last_rend}]"
                )
            else:
                logger.debug(f"  NO adjustment needed - coordinates unchanged")

        site_support_required = self._site_support_required()
        if site_support_required or (
            LRAA_Globals.LRAA_MODE == "MERGE"
            and LRAA_Globals.config.get("merge_repath_before_end_adjustment", False)
        ):
            # The reconstruction path can stop short of a site the model's end is about
            # to be trimmed to, and has_TSS / has_PolyA below read that path: such an
            # end would look unsupported and be voted past the site. Conversely, an end on
            # a site none of its sources reach comes off it here (merge_site_end_requires_
            # source_support), so the gate below sees it as unsupported and it is adjusted.
            num_reconstructed = len(transcripts)
            transcripts = self.assign_transcripts_paths_in_graph(
                transcripts,
                snap_terminals_for=transcripts,
                require_site_source_support=site_support_required,
            )
            logger.info(
                "[%s%s] -repath before end adjustment: %d of %d models dropped",
                contig_acc,
                contig_strand,
                num_reconstructed - len(transcripts),
                num_reconstructed,
            )

        # terminal_end_rule_own_vote_shared_first_intron: reads of all models with the
        # same first intron, the fallback vote of own_vote at the TSS end. Taken before
        # any end moves; read spans do not depend on the models' coordinates.
        shared_first_intron_reads.clear()
        if (
            LRAA_Globals.LRAA_MODE != "MERGE"
            and LRAA_Globals.config.get("terminal_TSS_end_rule", None) == "own_vote"
            and LRAA_Globals.config.get("terminal_end_rule_own_vote_shared_first_intron", False)
        ):
            for transcript in transcripts:
                key = _tss_first_intron(transcript)
                if key is None:
                    continue
                names = shared_first_intron_reads.setdefault(key, set())
                for mp in transcript.get_multipaths_evidence_assigned():
                    names.update(mp.get_read_names())

        for transcript in transcripts:
            _adjust_transcript_terminals_from_reads(transcript)

        # Terminal adjustment mutates exon coordinates but leaves the pre-adjustment
        # simple path in place. Refresh transcript paths against the current splice
        # graph so downstream filtering uses the adjusted terminal structure. The site
        # check repeats here, so neither this remap nor its trim puts an end back on a
        # site its sources do not reach; it is stateless, and an end adjusted onto a site
        # a source does reach keeps that site.
        transcripts = self.assign_transcripts_paths_in_graph(
            transcripts,
            snap_terminals_for=transcripts,
            require_site_source_support=site_support_required,
        )

        if LRAA_Globals.LRAA_MODE == "MERGE" and LRAA_Globals.config.get(
            "merge_dedupe_identical_models", False
        ):
            transcripts = collapse_identical_models(transcripts)

        #
        ###################

        # lighten the transcripts before returning them, unless running in MERGE mode
        # where downstream tools (merge tracking) need multipath evidence retained.
        if LRAA_Globals.LRAA_MODE != "MERGE":
            for transcript in transcripts:
                transcript.lighten()

        end_time = time.time()
        asm_time_min = (end_time - start_time) / 60

        logger.info(f"Assembly time for {mpg_token} is {asm_time_min:.2f} min.")

        if shard_store is not None:
            # Publish this component's transcripts as their own file, made visible
            # to the parent by a rename that either happens or does not.  A worker
            # killed before the rename leaves scratch the parent will not read; a
            # worker whose payload cannot be pickled fails here, in its own stack,
            # with the unit id in the message.  Neither outcome can be mistaken
            # for a result, which is what a queue could not promise: put() pickles
            # on a feeder thread, so it dropped an unserialisable payload while the
            # worker still exited 0, and a frame truncated by SIGKILL left the
            # parent blocked in _recv_bytes with no timeout to rescue it.  The
            # component index travels with the payload so the parent can restore
            # submission order regardless of which worker finishes first.
            shard_store.publish(component_counter, transcripts, token=mpg_token)
        else:
            return transcripts

    def _populate_read_multi_paths(
        self,
        contig_acc,
        contig_strand,
        contig_seq,
        bam_file,
        allow_spacers,
        restrict_splice_type,
        SE_read_encapsulation_mask=None,
        weight_reads=None,
    ):
        """
        Reads the alignments from the BAM and for each read traces it
        through a path in the graph.
        The path is stored as a multipath object with a count associated with the number of reads assigned to it.
        """

        global ITER
        ITER += 1

        # distill read alignments into unique multipaths (so if 10k alignments yield the same structure, there's one multipath with 10k count associated)
        mp_counter = MultiPathCounter()
        self._failed_read_names_for_rescue_by_reason = defaultdict(set)

        if bam_file is None:
            return mp_counter  # nothing to do here.

        # Weights belong to the bam this pass is about to read, so clear unconditionally
        # here. A run passes over several bams -- the splice graph reads the normalized
        # one while quantification reads the original, and discovery quants twice -- and
        # a weight surviving from one pass into another would scale reads that never
        # bore it. Clearing even when weighting is off is what keeps a disabled pass
        # from inheriting an enabled one's registry. Transcriptome rescue rebuilds
        # multipaths later in this same pass, so it still finds what is registered below.
        LRAA_Globals.reset_read_weight_registry()

        # Weights always apply. A weight is present exactly where thinning happened --
        # LRAA's own normalized bam, or a pre-normalized --bam_for_sg -- and an untagged
        # read weighs 1 (Pretty_alignment.get_normalization_weight), so this is a no-op on
        # a bam nobody thinned. That makes weighting a property of the DATA rather than a
        # mode: there is nothing for a caller to turn on, and no configuration in which
        # the splice graph honours the tag (it always has) while EM ignores it.
        #
        # weight_reads=False is the one deliberate exception: a caller says THIS pass must
        # not weight whatever bam it was handed. Discovery's pre-filter quantification
        # uses it, because its isoform gates are a mix of EM-derived quantities that would
        # follow a weight and integer tallies that cannot, and they have to agree.
        use_XW_weights = True if weight_reads is None else bool(weight_reads)
        # No primary-only guard here any more: alignment intake discards secondary and
        # supplementary records unconditionally, so the precondition XW weighting needs --
        # one acceptance probability per read, not per placement -- holds by construction
        # rather than by a flag a caller could get wrong.

        # PASA's fuzzlength, applied to read ends rather than pairwise (see
        # _snap_terminal_overhangs_into_introns). 0 = off.
        snap_overhang_fuzz = int(
            LRAA_Globals.config.get("snap_terminal_overhang_fuzz", 0) or 0
        )

        pretty_alignment_manager = Pretty_alignment_manager(self._splice_graph)

        pretty_alignments = pretty_alignment_manager.retrieve_pretty_alignments(
            contig_acc,
            contig_strand,
            contig_seq,
            bam_file,
            region_lend=self._splice_graph._region_lend,
            region_rend=self._splice_graph._region_rend,
            use_cache=True,
            restrict_splice_type=restrict_splice_type,
            try_correct_alignments=LRAA_Globals.config["try_correct_alignments"],
            SE_read_encapsulation_mask=SE_read_encapsulation_mask,
        )

        if LRAA_Globals.config.get(
            "rescue_unassigned_reads_via_transcriptome_alignment", False
        ):
            discarded_read_names_by_reason = (
                pretty_alignment_manager.get_last_discarded_read_names_by_reason()
            )
            self._failed_read_names_for_rescue_by_reason[
                IsoformReadRescue.RESCUE_CANDIDATE_LOW_PER_ID
            ].update(discarded_read_names_by_reason.get("low_perID", set()))

        # actually not using the updated base coverage, so can skip for now.
        #  - disabling # must redo base coverage and exon coverage assignments
        # - disabling # self._splice_graph.reset_exon_coverage_via_pretty_alignments(pretty_alignments)

        # grouping read alignments according to read pairings (for illumina PE data):
        # group alignments:  grouped_alignments['read_name'] = list(read1_pretty_alignment, read2_pretty_alignment, ...)
        grouped_alignments = self._group_alignments_by_read_name(pretty_alignments)

        logger.info(
            "[%s%s] -got %d pretty alignments grouped into %d alignment groups.",
            contig_acc,
            contig_strand,
            len(pretty_alignments),
            len(grouped_alignments),
        )

        # capture the read->path assignments:
        if LRAA_Globals.DEBUG:
            read_graph_mappings_ofh = open(f"__read_graph_mappings.dat.{ITER}", "a")

        # Optional read->path dump, off unless config['dump_read_path_map'] names a
        # prefix (settable via --config_update). Diagnostic only: it exists to measure
        # whether a streaming assignment pass can recompute paths read-locally.
        #
        # Appended, and tagged with the pass counter, because this function runs more
        # than once per contig/strand in discovery -- truncating would silently leave
        # only the last pass and make the dump look complete.
        read_path_dump_fh = None
        _dump_prefix = LRAA_Globals.config.get("dump_read_path_map") or None
        if _dump_prefix:
            read_path_dump_fh = open(
                f"{_dump_prefix}.{contig_acc}.{contig_strand}.read_paths.tsv", "at"
            )
            read_path_dump_fh.write(f"# pass {ITER}\n")
        canon_to_raw_seen = dict()

        logger.info(f"[{contig_acc}{contig_strand}] -start: mapping read alignments to the graph")
        num_alignments = len(grouped_alignments)

        # progress config
        show_progress = LRAA_Globals.config.get("show_progress_mapping", True)
        prefer_tqdm = LRAA_Globals.config.get("use_tqdm_progress", True)
        update_every_n = LRAA_Globals.config.get("mapping_update_every_n", 10000)
        update_interval = LRAA_Globals.config.get("mapping_update_interval_sec", 2.0)

        pbar = None
        if show_progress and prefer_tqdm and num_alignments > 0:
            try:
                import importlib

                _mod = importlib.import_module("tqdm")
                _tqdm = getattr(_mod, "tqdm", None)
                if _tqdm is not None:
                    pbar = _tqdm(
                        total=num_alignments,
                        desc="map-reads",
                        unit="reads",
                        leave=False,
                        dynamic_ncols=True,
                    )
            except Exception:
                pbar = None

        prev_time = time.time()
        last_time_update = prev_time
        # periodic INFO logging (separate from stderr progress)
        log_interval = LRAA_Globals.config.get("mapping_log_progress_interval_sec", 30.0)
        last_log_emit = prev_time
        # mapping counters for summary and periodic logging
        num_processed = 0
        num_kept = 0
        num_discard_spacer = 0
        num_no_path = 0
        # optional memory usage helper
        def _rss_mb():
            try:
                import psutil  # type: ignore
                return psutil.Process(os.getpid()).memory_info().rss / (1024.0 * 1024.0)
            except Exception:
                return None
        for i, group_key in enumerate(grouped_alignments):
            num_processed += 1
            if pbar is not None:
                try:
                    pbar.update(1)
                except Exception:
                    pass
            elif show_progress and num_alignments > 0:
                should_update = False
                if update_every_n and update_every_n > 0 and i % update_every_n == 0:
                    should_update = True
                now = time.time()
                if (
                    update_interval
                    and update_interval > 0
                    and now - last_time_update >= update_interval
                ):
                    should_update = True
                if should_update:
                    frac_done = i / num_alignments * 100
                    time_delta = now - prev_time
                    proc = max(i, 1)
                    rate = proc / max(now - prev_time, 1e-6)
                    sys.stderr.write(
                        f"\r[{i} / {num_alignments} =  {frac_done:.2f} rate={rate:.3e} reads/sec    "
                    )
                    sys.stderr.flush()
                    last_time_update = now

            grouped_pretty_alignments = grouped_alignments[group_key]
            read_name = grouped_pretty_alignments[0].get_read_name()

            # print("{}\t{}".format(read_name, len(grouped_pretty_alignments)))
            paths_list = list()
            path_candidates = list()  # (path, (lend, rend), norm_weight) per pretty_alignment
            path_tail_positions = list()  # 3' tail coord, or None, parallel to path_candidates
            read_type = None
            read_id_for_weight = None
            if use_XW_weights:
                # Register before anything can reject this read: reads that fail graph
                # mapping go to transcriptome rescue, which rebuilds their multipaths
                # after minimap2 has discarded the bam tags. The registry is keyed on
                # the read name's compact ID, so a weight recorded now is found there.
                #
                # Provisional, from the first record rather than combined across the
                # group: acceptance probability belongs to a record, so a max or a sum
                # would describe a read that was never observed. Under the primary-only
                # requirement there is one record anyway; when a path is selected below,
                # that record's own weight is written authoritatively.
                read_id_for_weight = MultiPath._coerce_read_identifier(None, read_name)
                LRAA_Globals.register_read_weight(
                    read_id_for_weight,
                    grouped_pretty_alignments[0].get_normalization_weight(),
                )

            for pretty_alignment in grouped_pretty_alignments:
                if read_type is None:
                    read_type = pretty_alignment.get_read_type()

                read_segments = pretty_alignment.get_pretty_alignment_segments()
                snapped = False
                if snap_overhang_fuzz > 0:
                    snapped_segments = self._snap_terminal_overhangs_into_introns(
                        read_segments, snap_overhang_fuzz
                    )
                    if snapped_segments != read_segments:
                        read_segments = snapped_segments
                        snapped = True

                path = self._map_read_to_graph(
                    read_segments,
                    snap_nearby_boundary_features=True,
                    left_soft_clipping=pretty_alignment.left_soft_clipping,
                    right_soft_clipping=pretty_alignment.right_soft_clipping,
                )

                logger.log(LRAA_Globals.TRACE, 
                    "pretty_alignment: {} maps to graph path: {}".format(
                        pretty_alignment, path
                    )
                )
                if path and path != SPACER:
                    assert path[0] != SPACER, "path[0] is SPACER, not allowed"
                    assert path[-1] != SPACER, "path[-1] is SPACER, not allowed"
                    paths_list.append(path)
                    try:
                        if snapped:
                            span = (read_segments[0][0], read_segments[-1][1])
                        else:
                            span = pretty_alignment.get_alignment_span()
                    except Exception:
                        span = None
                    try:
                        aln_weight = pretty_alignment.get_normalization_weight()
                    except Exception:
                        aln_weight = 1.0
                    path_candidates.append((path, span, aln_weight))
                    # Genomic coordinate of this read's own 3' terminus, recorded
                    # only when the clip there carries polyA tail evidence. Held
                    # as a position rather than a bare flag so a filter can ask
                    # whether the evidence sits at a model's terminus or somewhere
                    # else entirely along it.
                    tail_pos = None
                    if (
                        span is not None
                        and pretty_alignment.has_external_tail_evidence()
                    ):
                        tail_pos = (
                            span[1]
                            if pretty_alignment.get_strand() == "+"
                            else span[0]
                        )
                    path_tail_positions.append(tail_pos)

            ## not allowing spacers in paths
            paths_list_no_spacers = list()
            candidates_no_spacers = list()
            tails_no_spacers = list()
            for idx, path in enumerate(paths_list):
                if SPACER not in path:
                    paths_list_no_spacers.append(path)
                    candidates_no_spacers.append(path_candidates[idx])
                    tails_no_spacers.append(path_tail_positions[idx])
                else:
                    num_discard_spacer += 1
                    if LRAA_Globals.config.get(
                        "rescue_unassigned_reads_via_transcriptome_alignment", False
                    ):
                        self._failed_read_names_for_rescue_by_reason[
                            IsoformReadRescue.RESCUE_CANDIDATE_SPACER_PATH
                        ].add(read_name)
                    if LRAA_Globals.DEBUG:
                        read_graph_mappings_ofh.write(
                            "\t".join(
                                [
                                    read_name,
                                    str(grouped_pretty_alignments),
                                    str(paths_list),
                                    "DISCARDED-SPACER",
                                ]
                            )
                            + "\n"
                        )

            if paths_list_no_spacers:
                # take first one to represent this read
                chosen_path, chosen_span, chosen_weight = candidates_no_spacers[0]
                paths_list = [chosen_path]
                num_kept += 1
                if chosen_span is not None:
                    self._read_name_to_span[read_name] = chosen_span
                chosen_tail_pos = tails_no_spacers[0]
                if chosen_tail_pos is not None:
                    self._read_name_to_tail_pos[read_name] = chosen_tail_pos
                if use_XW_weights:
                    # This record is the read, so its weight is the read's weight; it
                    # supersedes the provisional one registered above.
                    LRAA_Globals.register_read_weight(
                        read_id_for_weight, chosen_weight
                    )
                if read_path_dump_fh is not None:
                    # read_name -> the path chosen to represent it, rendered by genomic
                    # coordinates rather than node ids so it can be matched against
                    # another run's. Written to measure whether a streaming assignment
                    # pass can recompute paths read-locally, and how many full-bam reads
                    # land on paths a normalized-bam pass already resolved.
                    canon = self._splice_graph.canonical_simple_path(chosen_path)
                    raw = tuple(chosen_path)
                    prior = canon_to_raw_seen.get(canon)
                    if prior is not None and prior != raw:
                        # Checked over every path, assigned or not. Paths with no
                        # compatible transcript are the majority of the cache a streaming
                        # pass would consult, so a collision among those would inflate its
                        # hit rate just as badly as one among the assigned paths.
                        raise RuntimeError(
                            "canonical path rendering is not injective: {} renders both "
                            "{} and {}".format(canon, prior, raw)
                        )
                    canon_to_raw_seen[canon] = raw
                    read_path_dump_fh.write("{}\t{}\n".format(read_name, canon))
            else:
                num_no_path += 1
                if LRAA_Globals.config.get(
                    "rescue_unassigned_reads_via_transcriptome_alignment", False
                ):
                    self._failed_read_names_for_rescue_by_reason[
                        IsoformReadRescue.RESCUE_CANDIDATE_NO_GRAPH_PATH
                    ].add(read_name)
                continue

            # Construct MultiPath storing the single read name so ID-based uniqueness
            # can be enforced during aggregation.
            store_names = True
            mp = MultiPath(
                self._splice_graph,
                paths_list,
                read_types={read_type},
                read_names={read_name} if store_names else set(),
                read_count=1,
            )

            logger.log(LRAA_Globals.TRACE, "paths_list: {} -> mp: {}".format(paths_list, mp))

            # Add to multipath counter and capture canonical mp for attaching read ID
            mp_pair = mp_counter.add(mp)
            canonical_mp, _ = mp_pair.get_multipath_and_count()

            # If external read tracking stores are available, persist mp_id -> read_id
            try:
                name_store = getattr(LRAA_Globals, "READ_NAME_STORE", None)
                mp_store = getattr(LRAA_Globals, "MP_READ_ID_STORE", None)
                if name_store is not None and mp_store is not None:
                    rid = name_store.get_or_add(read_name)
                    mp_store.append(canonical_mp.get_id(), rid)
            except Exception:
                pass

            if LRAA_Globals.DEBUG:
                # Report the canonical multipath so that rnames can be resolved via external stores
                read_graph_mappings_ofh.write(
                    "\t".join([read_name, str(pretty_alignment), str(canonical_mp)])
                    + "\n"
                )

            # periodic INFO logs (besides stderr progress bar) for better observability
            if log_interval and log_interval > 0:
                now = time.time()
                if now - last_log_emit >= float(log_interval):
                    frac = (i + 1) / max(num_alignments, 1)
                    rate = (i + 1) / max(now - prev_time, 1e-6)
                    rss = _rss_mb()
                    mem_txt = f" rss={rss:.1f}MB" if rss is not None else ""
                    logger.info(
                        f"[{contig_acc}{contig_strand}] [map-reads] {i+1}/{num_alignments} ({frac*100:.2f}%) kept={num_kept} discard_spacer={num_discard_spacer} no_path={num_no_path} rate={rate:.2f}/s{mem_txt}"
                    )
                    last_log_emit = now

        if read_path_dump_fh is not None:
            read_path_dump_fh.close()
            # Immediately re-derive every read's path the way a streaming pass would,
            # against this same graph and this same LRAA object. Diffing the two dumps
            # then isolates path computation: two separate invocations could not be
            # compared, since node ids are process-global counters and independently
            # built graphs may differ.
            try:
                import StreamingQuant

                StreamingQuant.dump_streaming_paths(
                    bam_file,
                    contig_acc,
                    contig_strand,
                    contig_seq,
                    self,
                    f"{_dump_prefix}.{contig_acc}.{contig_strand}.stream_paths.tsv",
                    try_correct_alignments=LRAA_Globals.config[
                        "try_correct_alignments"
                    ],
                    region_lend=self._splice_graph._region_lend,
                    region_rend=self._splice_graph._region_rend,
                )
            except Exception as exc:
                logger.error("streaming path parity dump failed: %s", exc)
                raise

        if LRAA_Globals.DEBUG:
            read_graph_mappings_ofh.close()

            with open(f"__mp_counter.{ITER}", "a") as mp_counter_ofh:
                print(str(mp_counter), file=mp_counter_ofh)

        if pbar is not None:
            try:
                pbar.close()
            except Exception:
                pass
        elif show_progress and num_alignments > 0:
            try:
                sys.stderr.write("\n")
                sys.stderr.flush()
            except Exception:
                pass

        # Final summary and completion log
        logger.info(
            f"[{contig_acc}{contig_strand}] -done: mapping read alignments to the graph; total={num_processed} kept={num_kept} discard_spacer={num_discard_spacer} no_path={num_no_path}"
        )

        return mp_counter

    def _snap_terminal_overhangs_into_introns(self, segments, fuzz):
        """Trim a read end that runs at most `fuzz` bp past a splice site into an intron.

        PASA's assembler (pasa_cpp canMerge/mergeAlignments, fuzzlength 20) treats a
        terminal exon that overhangs a splice site of an overlapping alignment by up to
        fuzzlength bases as compatible with it, and the merged structure takes the
        splice site. Done here once per read, against the introns of this graph: a
        first segment whose left end lies inside an intron, within `fuzz` of that
        intron's acceptor-side exon start and still reaching past it, is moved to that
        exon start; likewise the right end of a last segment to the donor-side exon end.
        Without it each such read adds its own sub-chain path.

        Returns a new segment list (the input is not modified), or the input itself
        when nothing moved.
        """
        sg = self._splice_graph
        new_segments = None

        lend, rend = segments[0]
        best = None
        for intron in sg.get_overlapping_introns(lend, lend):
            intron_lend, intron_rend = intron.get_coords()
            exon_start = intron_rend + 1
            if intron_lend <= lend < exon_start <= lend + fuzz and rend >= exon_start:
                if best is None or exon_start < best:
                    best = exon_start
        if best is not None:
            new_segments = [list(seg) for seg in segments]
            new_segments[0][0] = best

        lend, rend = (new_segments or segments)[-1]
        best = None
        for intron in sg.get_overlapping_introns(rend, rend):
            intron_lend, intron_rend = intron.get_coords()
            exon_end = intron_lend - 1
            if rend - fuzz <= exon_end < rend <= intron_rend and lend <= exon_end:
                if best is None or exon_end > best:
                    best = exon_end
        if best is not None:
            if new_segments is None:
                new_segments = [list(seg) for seg in segments]
            new_segments[-1][1] = best

        return segments if new_segments is None else new_segments

    def _snap_terminals_to_boundary_nodes(self, transcript, path):
        """
        Make a model's coordinates agree with the TSS/POLYA node its path ends on.

        has_TSS()/has_PolyA() read the path, but everything downstream that asks
        where the model ends -- the internal-priming test, the PAS scan, the GTF --
        reads the exon coordinates. refine_{TSS,PolyA}_simple_path trims the path to
        a boundary node lying up to max_dist_between_alt_{TSS,polyA}_sites/2 inside
        the terminal exon, and nothing wrote that node's position back, so a model
        could report PolyA "True" for a site that is not its 3' end. Measured: a
        model on the read-end stack in front of a genomic A-run kept that end while
        its path ended on a POLYA node 17 bp upstream, and came out both PolyA and
        InternalPriming.

        Moves an end only inward, onto a node lying within that terminal exon; a
        node outside it is left alone rather than extended to -- except, with
        snap_models_to_adjacent_sites, a node within half the alt-site window beyond the
        end, which only the adjacency snap puts on the path.
        """
        exons = [list(seg) for seg in transcript.get_exon_segments()]
        splice_graph = self.get_splice_graph()

        def boundary_pos(node_id, side):
            if not isinstance(node_id, str) or not node_id.startswith(
                ("TSS:", "POLYA:")
            ):
                return None
            lend, rend = splice_graph.get_node_obj_via_id(node_id).get_coords()
            return lend if side == "left" else rend

        new_lend, new_rend = exons[0][0], exons[-1][1]

        # snap_models_to_adjacent_sites: the node may also lie just beyond the end, where
        # _snap_nearby_boundary_features_to_path put it (adjacent to the terminal node,
        # within half the alt-site window); the end then moves out onto it.
        outward_max = None
        if LRAA_Globals.config.get("snap_models_to_adjacent_sites", False):

            def half_window(node_id):
                key = (
                    "max_dist_between_alt_TSS_sites"
                    if node_id.startswith("TSS:")
                    else "max_dist_between_alt_polyA_sites"
                )
                return int(LRAA_Globals.config[key] / 2)

            outward_max = half_window

        pos = boundary_pos(path[0], "left")
        if pos is not None and exons[0][0] < pos <= exons[0][1]:
            new_lend = pos
        elif (
            pos is not None
            and outward_max is not None
            and 0 < exons[0][0] - pos <= outward_max(path[0])
        ):
            new_lend = pos

        pos = boundary_pos(path[-1], "right")
        if pos is not None and exons[-1][0] <= pos < exons[-1][1]:
            new_rend = pos
        elif (
            pos is not None
            and outward_max is not None
            and 0 < pos - exons[-1][1] <= outward_max(path[-1])
        ):
            new_rend = pos

        if (new_lend, new_rend) == (exons[0][0], exons[-1][1]):
            return
        if new_lend > new_rend:
            # single-exon model whose two boundary nodes cross: leave it unchanged
            return

        logger.debug(
            "snap %s to boundary nodes: [%d-%d] -> [%d-%d]",
            transcript.get_transcript_id(),
            exons[0][0],
            exons[-1][1],
            new_lend,
            new_rend,
        )
        exons[0][0] = new_lend
        exons[-1][1] = new_rend
        transcript._exon_segments = exons
        transcript._lend = new_lend
        transcript._rend = new_rend
        transcript._cdna_len = sum(seg[1] - seg[0] + 1 for seg in exons)

    @staticmethod
    def _full_window_trim_enabled():
        return LRAA_Globals.LRAA_MODE == "MERGE" and LRAA_Globals.config.get(
            "merge_trim_to_boundary_full_alt_site_window", False
        )

    @staticmethod
    def _site_support_required():
        return LRAA_Globals.LRAA_MODE == "MERGE" and LRAA_Globals.config.get(
            "merge_site_end_requires_source_support", False
        )

    @staticmethod
    def _alt_site_windows():
        return (
            LRAA_Globals.config["max_dist_between_alt_TSS_sites"],
            LRAA_Globals.config["max_dist_between_alt_polyA_sites"],
        )

    def _path_without_unsupported_site_ends(self, transcript, segments, path, full_window_trim):
        """Merge: `path` for this model with terminal TSS / POLYA nodes its sources do not
        reach taken off (merge_site_end_requires_source_support).

        The merge's graph is not split at model ends, so a model that needs a node for its
        splice site can run to a site at that node's far edge, or be trimmed onto one, past
        all its sources. The model is mapped again without the trim for that site type, so
        no coordinate moves onto the site, then the node is removed if the path still ends
        on it. A path that would lose its last exon is left as it was.
        """
        lends, rends = source_model_end_coords(transcript)
        if not lends:
            return path
        splice_graph = self.get_splice_graph()
        TSS_window, PolyA_window = self._alt_site_windows()

        def unsupported_kind(node_id, source_ends, coord_index):
            if not isinstance(node_id, str) or not node_id.startswith(("TSS:", "POLYA:")):
                return None
            kind = "TSS" if node_id.startswith("TSS:") else "PolyA"
            site = splice_graph.get_node_obj_via_id(node_id).get_coords()[coord_index]
            window = TSS_window if kind == "TSS" else PolyA_window
            if site_end_supported(site, source_ends, window):
                return None
            taken_off.append((kind, site, min(abs(end - site) for end in source_ends)))
            return kind

        taken_off = []
        kinds = {unsupported_kind(path[0], lends, 0), unsupported_kind(path[-1], rends, 1)}
        kinds.discard(None)
        if not kinds:
            return path

        untrimmed = self._map_read_to_graph(
            segments,
            refine_TSS_simple_path="TSS" not in kinds,
            refine_PolyA_simple_path="PolyA" not in kinds,
            full_window_boundary_trim=full_window_trim,
        )
        stripped = list(path if untrimmed is None or SPACER in untrimmed else untrimmed)
        taken_off = []
        while len(stripped) > 1 and unsupported_kind(stripped[0], lends, 0):
            stripped = stripped[1:]
        while len(stripped) > 1 and unsupported_kind(stripped[-1], rends, 1):
            stripped = stripped[:-1]
        if Simple_path_utils.count_exons_in_simple_path(stripped) == 0:
            logger.info("  SITE_END_KEPT %s: no exon left", transcript.get_transcript_id())
            return path
        for kind, site, nearest in taken_off:
            logger.info(
                "  SITE_END_REMOVED %s %s site=%d nearest_source=%d",
                transcript.get_transcript_id(),
                kind,
                site,
                nearest,
            )
        return stripped

    def _boundary_site_positions(self):
        """(TSS, PolyA) sorted site coordinates in this splice graph."""
        if self._boundary_sites_cache is None:
            TSS_sites, PolyA_sites = [], []
            for node in self.get_splice_graph()._splice_graph.nodes:
                node_id = node.get_id()
                if isinstance(node_id, str) and node_id.startswith("TSS:"):
                    TSS_sites.append(node.get_coords()[0])
                elif isinstance(node_id, str) and node_id.startswith("POLYA:"):
                    PolyA_sites.append(node.get_coords()[0])
            self._boundary_sites_cache = (sorted(TSS_sites), sorted(PolyA_sites))
        return self._boundary_sites_cache

    def assign_transcripts_paths_in_graph(
        self,
        transcripts,
        snap_terminals_for=None,
        keep_boundary_annotations_for=None,
        require_site_source_support=False,
    ):
        """
        Assigns paths in the splice graph to input transcripts.
        Returns a filtered list containing only transcripts that were successfully mapped.
        Transcripts that cannot be mapped are logged as warnings and excluded from the result.

        snap_terminals_for: optional collection of transcripts (matched by identity)
        whose terminal exon ends are moved onto the TSS/POLYA node their remapped path
        ends on -- see _snap_terminals_to_boundary_nodes. Pass only models this run
        assembled; reference/imported models keep their coordinates.

        keep_boundary_annotations_for: optional collection of transcripts (matched by
        identity) whose TSS / PolyA flags and read counts are kept as they were on
        entry. The remap sets these from the path's end nodes, which is right when the
        graph is the one the model was built on and wrong when it is not: the final
        quant rebuilds the graph, and refine_{TSS,PolyA}_simple_path there can trim a
        path onto a boundary node up to max_dist_between_alt_*_sites / 2 inside the
        terminal exon, so the model would claim that node's site and support while its
        coordinates -- which quantification does not change -- still end elsewhere. The
        path itself is still replaced, since reads are assigned against it.

        require_site_source_support: merge only, see _path_without_unsupported_site_ends.
        """
        snap_ids = (
            {id(t) for t in snap_terminals_for} if snap_terminals_for else set()
        )
        snap_models_to_sites = bool(
            LRAA_Globals.config.get("snap_models_to_adjacent_sites", False)
        )

        # Merge only: a model whose end lies within the whole alt-site window of a
        # TSS/PolyA node in its terminal exon is trimmed onto that node, not only within
        # half of it. Sites are defined by pooling ends within that window
        # (aggregate_sites_within_window), but the half-window trim left a model with no
        # boundary call of its own, ending 26-50 bp beyond a site, as a separate model
        # beside the site-anchored one: a near-duplicate the merge exists to collapse.
        # MEASURED (ALS ref-guided cluster-guided merge, v0.45.0): 2,047 of 2,428 same-chain
        # model pairs with both ends within 50 bp were such a TSS-less end 26-50 bp
        # upstream of a TSS-anchored model. A model carrying its own call starts or ends
        # on its own node, which refinement leaves alone.
        full_window_trim = self._full_window_trim_enabled()

        splice_graph = self.get_splice_graph()
        contig_acc = splice_graph.get_contig_acc() if splice_graph else "?"
        contig_strand = splice_graph.get_contig_strand() if splice_graph else "?"
        total_transcripts = len(transcripts) if transcripts is not None else 0

        logger.info(
            "[%s%s] -start: assigning transcript paths in graph; total=%d",
            contig_acc,
            contig_strand,
            total_transcripts,
        )

        if not transcripts:
            logger.info(
                "[%s%s] -done: assigning transcript paths in graph; total=0",
                contig_acc,
                contig_strand,
            )
            return []  # Return empty list instead of None

        show_progress = LRAA_Globals.config.get(
            "show_progress_assign_transcripts", True
        )
        prefer_tqdm = LRAA_Globals.config.get("use_tqdm_progress", True)
        update_every_n = LRAA_Globals.config.get(
            "assign_transcripts_update_every_n", 500
        )
        update_interval = float(
            LRAA_Globals.config.get("assign_transcripts_update_interval_sec", 5.0)
        )

        pbar = None
        if show_progress and prefer_tqdm and total_transcripts > 0:
            try:
                import importlib

                _mod = importlib.import_module("tqdm")
                _tqdm = getattr(_mod, "tqdm", None)
                if _tqdm is not None:
                    pbar = _tqdm(
                        total=total_transcripts,
                        desc="assign-transcripts",
                        unit="tx",
                        leave=False,
                        dynamic_ncols=True,
                    )
            except Exception:
                pbar = None

        prev_time = time.time()
        last_time_update = prev_time

        skipped_transcript_ids = []  # track IDs of transcripts that failed to map
        successfully_mapped = []  # track transcripts that were successfully mapped

        keep_ids = (
            {id(t) for t in keep_boundary_annotations_for}
            if keep_boundary_annotations_for
            else set()
        )

        for idx, transcript in enumerate(transcripts, 1):
            kept_boundary = (
                transcript.get_boundary_annotations()
                if id(transcript) in keep_ids
                else None
            )
            # A path is valid only for the splice graph that produced it. Clear
            # paths inherited from earlier ME/SE graph instances before remapping.
            transcript.clear_simple_path()
            logger.debug("-mapping transcript to graph: {}".format(transcript))
            segments = transcript.get_exon_segments()
            # snap_models_to_adjacent_sites: this run's models take a site node that
            # sits directly against their terminal node, as reads do; a model has no
            # soft clip. Only models whose ends _snap_terminals_to_boundary_nodes then
            # moves onto the node, so a flag never names a site the model doesn't end on.
            snap_adjacent = snap_models_to_sites and id(transcript) in snap_ids
            path = self._map_read_to_graph(
                segments,
                refine_TSS_simple_path=True,
                refine_PolyA_simple_path=True,
                full_window_boundary_trim=full_window_trim,
                snap_nearby_boundary_features=snap_adjacent,
                left_soft_clipping=0 if snap_adjacent else None,
                right_soft_clipping=0 if snap_adjacent else None,
            )
            logger.debug(str(transcript) + " maps to graph as " + str(path))

            # Handle transcripts that fail to map to the splice graph
            if path is None:
                error_msg = (
                    f"Warning: Input transcript {transcript.get_transcript_id()} has no path in graph - skipping.\n"
                    f"  Transcript: {transcript}\n"
                    f"  Segments: {segments}\n"
                    f"  Contig: {self._splice_graph.get_contig_acc()}\n"
                    f"  Strand: {self._splice_graph.get_contig_strand()}\n"
                    f"  TSS/PolyA mode: infer_TSS={LRAA_Globals.config.get('infer_TSS', False)}, "
                    f"infer_PolyA={LRAA_Globals.config.get('infer_PolyA', False)}\n"
                    f"  min_feature_frac_overlap: {LRAA_Globals.config.get('min_feature_frac_overlap', 0.50)}\n"
                )
                # Try to get overlapping exons for diagnostics
                if segments:
                    try:
                        first_seg = segments[0]
                        overlapping_exons = self._splice_graph.get_overlapping_exon_segments(
                            first_seg[0], first_seg[1]
                        )
                        error_msg += f"  Overlapping exons for first segment {first_seg}: {len(overlapping_exons)} found\n"
                        if overlapping_exons:
                            error_msg += f"    First 5: {[str(e) for e in overlapping_exons[:5]]}\n"
                        else:
                            error_msg += "  No overlapping exons found - transcript coordinates may not match splice graph.\n"
                    except Exception as e:
                        error_msg += f"  Could not query overlapping exons: {e}\n"

                if LRAA_Globals.LRAA_MODE == "MERGE":
                    error_msg += (
                        "  This can occur when merging GTFs with coordinate variations. "
                        "The transcript will be skipped.\n"
                    )

                logger.warning(error_msg)
                skipped_transcript_ids.append(transcript.get_transcript_id())
                continue  # Skip this transcript and move to the next

            if SPACER in path:
                logger.warning(
                    f"Warning: Found SPACER in input transcript {transcript.get_transcript_id()} with path {path} - skipping."
                )
                skipped_transcript_ids.append(transcript.get_transcript_id())
                continue  # Skip this transcript too

            if require_site_source_support:
                path = self._path_without_unsupported_site_ends(
                    transcript, segments, path, full_window_trim
                )

            transcript.set_simple_path(path)
            transcript.refresh_boundary_annotations_from_simple_path()
            if id(transcript) in snap_ids:
                self._snap_terminals_to_boundary_nodes(transcript, path)

            # Keep boundary counts synchronized with remapped graph paths.
            # During quant-only / final-quant passes, a transcript can gain a
            # TSS or PolyA boundary node when its coordinates are remapped to
            # the current splice graph. Refresh the flags first so booleans and
            # *_read_count fields both reflect the remapped path.
            seen_node_ids = set()
            for node_id in (path[0], path[-1]):
                if node_id in seen_node_ids:
                    continue
                seen_node_ids.add(node_id)
                if not isinstance(node_id, str):
                    continue
                if node_id.startswith("TSS:"):
                    TSS_node = splice_graph.get_node_obj_via_id(node_id)
                    transcript.set_TSS_read_count(TSS_node.get_read_support())
                    transcript.record_cluster_kept_site(TSS_node, "TSS")
                elif node_id.startswith("POLYA:"):
                    polyA_obj = splice_graph.get_node_obj_via_id(node_id)
                    transcript.set_PolyA_read_count(polyA_obj.get_read_support())
                    transcript.record_cluster_kept_site(polyA_obj, "PolyA")
                    # as in MultiPath.toTranscript; never cleared here, since a graph
                    # rebuilt from models does not re-derive the sparing
                    ip_spared = polyA_obj.get_ip_spared()
                    if ip_spared is not None:
                        transcript.set_polyA_IP_spared(ip_spared)

            if kept_boundary is not None:
                transcript.set_boundary_annotations(kept_boundary)

            successfully_mapped.append(transcript)  # Add to successfully mapped list

            if pbar is not None:
                try:
                    pbar.update(1)
                except Exception:
                    pass
            elif show_progress and total_transcripts > 0:
                should_update = False
                if update_every_n and update_every_n > 0 and idx % update_every_n == 0:
                    should_update = True
                now = time.time()
                if (
                    update_interval
                    and update_interval > 0
                    and now - last_time_update >= update_interval
                ):
                    should_update = True
                if should_update:
                    frac_done = idx / total_transcripts * 100.0
                    rate = idx / max(now - prev_time, 1e-6)
                    sys.stderr.write(
                        f"\rassign-transcripts {idx}/{total_transcripts} ({frac_done:.2f}%) rate={rate:.2f}/s"
                    )
                    sys.stderr.flush()
                    last_time_update = now

        if pbar is not None:
            try:
                pbar.close()
            except Exception:
                pass
        elif show_progress and total_transcripts > 0:
            try:
                sys.stderr.write("\n")
                sys.stderr.flush()
            except Exception:
                pass

        # Report summary if any transcripts were skipped
        if skipped_transcript_ids:
            logger.warning(
                "[%s%s] Skipped %d transcript(s) that could not be mapped to splice graph: %s",
                contig_acc,
                contig_strand,
                len(skipped_transcript_ids),
                ", ".join(skipped_transcript_ids[:10]) + ("..." if len(skipped_transcript_ids) > 10 else "")
            )

        logger.info(
            "[%s%s] -done: assigning transcript paths in graph; total=%d, mapped=%d, skipped=%d",
            contig_acc,
            contig_strand,
            total_transcripts,
            len(successfully_mapped),
            len(skipped_transcript_ids),
        )

        return successfully_mapped  # Return only successfully mapped transcripts

    def _group_alignments_by_read_name(self, pretty_alignments):

        grouped_alignments = defaultdict(list)

        for pretty_alignment in pretty_alignments:
            group_key = self._get_alignment_group_key(pretty_alignment)
            grouped_alignments[group_key].append(pretty_alignment)

        return grouped_alignments

    def _get_alignment_group_key(self, pretty_alignment):
        read_name = pretty_alignment.get_read_name()
        try:
            span_lend, _ = pretty_alignment.get_alignment_span()
        except Exception:
            span_lend = None

        return (read_name, span_lend)

    @staticmethod
    def _own_end_for_trim(segments, full_window_boundary_trim):
        """(lend, rend) to measure the TSS / PolyA trim from, or None for the node edge."""
        if full_window_boundary_trim and LRAA_Globals.config.get(
            "merge_trim_from_model_end", False
        ):
            return (segments[0][0], segments[-1][1])
        return None

    def _map_read_to_graph(
        self,
        alignment_segments,
        refine_TSS_simple_path=True,
        refine_PolyA_simple_path=True,
        snap_nearby_boundary_features=False,
        left_soft_clipping=None,
        right_soft_clipping=None,
        full_window_boundary_trim=False,
    ):

        logger.log(LRAA_Globals.TRACE, "incoming segments: {}".format(alignment_segments))

        path = list()

        num_segments = len(alignment_segments)

        for i in range(num_segments):

            segment = alignment_segments[i]

            path_part = None

            ## determine type of segment
            if i == 0 and num_segments == 1:
                # single exon segment type
                path_part = self._map_segment_to_graph_SINGLE(segment)
            elif i == 0:
                # initial segment
                path_part = self._map_segment_to_graph_INITIAL(segment)
            elif i == num_segments - 1:
                # terminal segment
                path_part = self._get_intron_node_id(alignment_segments[i - 1], segment)
                if not path_part:
                    path_part = [SPACER]
                terminal_segment = self._map_segment_to_graph_TERMINAL(segment)
                if not terminal_segment and path_part != [SPACER]:
                    terminal_segment = [SPACER]
                if terminal_segment:
                    path_part.extend(terminal_segment)
            else:
                # internal segment
                #   first, get preceding intron
                path_part = self._get_intron_node_id(alignment_segments[i - 1], segment)
                if not path_part:
                    path_part = [SPACER]
                internal_segment = self._map_segment_to_graph_INTERNAL(segment)
                if not internal_segment and path_part != [SPACER]:
                    internal_segment = [SPACER]
                if internal_segment:
                    path_part.extend(internal_segment)

            logger.log(LRAA_Globals.TRACE, "segment: {}  mapped to {}".format(segment, path_part))

            if path_part:
                path.extend(path_part)
                # print("\tpath extended to: {}".format(path))
            else:
                if len(path) == 0 or path[-1] != SPACER:
                    path.append(SPACER)  # spacer

        if snap_nearby_boundary_features:
            path = self._snap_nearby_boundary_features_to_path(
                alignment_segments, path, left_soft_clipping, right_soft_clipping
            )

        # combined_graph_reuse_ME_graph: a site the SE pass alone called marks the end of
        # unspliced isoforms only; a spliced path (read or model) never takes it.
        SE_only_sites = getattr(self._splice_graph, "_SE_only_site_ids", None)
        if SE_only_sites and num_segments > 1:
            path = [node for node in path if node not in SE_only_sites]
        if getattr(self._splice_graph, "_reused_ME_graph", False):
            path = self._drop_unattached_terminal_sites(path)

        # refine path

        if SPACER in path:
            path = Simple_path_utils.trim_terminal_spacers(path)

        # The model's own ends, for the full-window trim's distance test.
        own_end = self._own_end_for_trim(alignment_segments, full_window_boundary_trim)

        if (
            refine_TSS_simple_path
            and any(
                isinstance(node, str) and node != SPACER and node.startswith("TSS:")
                for node in path
            )
        ):
            path = Simple_path_utils.refine_TSS_simple_path(
                self.get_splice_graph(),
                path,
                full_window=full_window_boundary_trim,
                own_end=own_end,
            )

        if (
            refine_PolyA_simple_path
            and any(
                isinstance(node, str)
                and node != SPACER
                and node.startswith("POLYA:")
                for node in path
            )
        ):
            path = Simple_path_utils.refine_PolyA_simple_path(
                self.get_splice_graph(),
                path,
                full_window=full_window_boundary_trim,
                own_end=own_end,
            )

        if Simple_path_utils.count_exons_in_simple_path(path) == 0:
            logger.log(LRAA_Globals.TRACE, "path {} has no exons. Ignoring path.".format(path))
            return None

        if SPACER in path:
            path = self._remove_stutters(path)

        path = Simple_path_utils.add_spacers_between_disconnected_nodes(
            self.get_splice_graph(), path
        )

        # if SPACER in path:
        #    path = self._try_easy_fill_spacers(path)

        return path

    def _drop_unattached_terminal_sites(self, path):
        """combined_graph_reuse_ME_graph: a TSS/PolyA node picked up at a path end by
        the alt-site window but not attached to the path's end exon is dropped.

        In the reused ME graph a site's exon can end short of an SE model or read
        that ends within half the window of it, with no node in between (no all-read
        coverage fills the gap). The site then sits across a hole from the path and
        add_spacers_between_disconnected_nodes would turn it into a spacer, dropping the
        read or model. The path simply does not reach the site."""
        sg = self._splice_graph
        nodes = [n for n in path if n != SPACER]
        if len(nodes) < 2:
            return path

        def is_site(node_id):
            return isinstance(node_id, str) and node_id.startswith(("TSS:", "POLYA:"))

        out = list(path)
        first, second = nodes[0], nodes[1]
        if is_site(first) and not is_site(second):
            a, b = sg.get_node_obj_via_id(first), sg.get_node_obj_via_id(second)
            if not sg._splice_graph.has_edge(a, b):
                out.remove(first)
        last, penult = nodes[-1], nodes[-2]
        if is_site(last) and not is_site(penult) and last in out:
            a, b = sg.get_node_obj_via_id(penult), sg.get_node_obj_via_id(last)
            if not sg._splice_graph.has_edge(a, b):
                out.remove(last)
        return out

    def _snap_nearby_boundary_features_to_path(
        self, alignment_segments, path, left_soft_clipping, right_soft_clipping
    ):
        if not alignment_segments or not path:
            return path

        contig_strand = self._splice_graph.get_contig_strand()

        left_boundary = alignment_segments[0][0]
        right_boundary = alignment_segments[-1][1]

        # TODO: This currently only attaches a nearby terminal feature when it is
        # directly adjacent to the terminal read-path node. Instead, search by
        # traversing the splice graph within the configured terminal-site window,
        # prioritize candidate TSS/PolyA nodes by read support, and shrink or
        # expand the read path as needed so it contains the selected terminal
        # boundary while remaining a valid splice-graph path.
        if contig_strand == "+":
            left_feature_type = TSS
            left_max_dist = int(LRAA_Globals.config["max_dist_between_alt_TSS_sites"] / 2)
            left_soft_clip_ok = (
                left_soft_clipping is not None
                and left_soft_clipping <= LRAA_Globals.config["max_soft_clip_at_TSS"]
            )
            right_feature_type = PolyAsite
            right_max_dist = int(
                LRAA_Globals.config["max_dist_between_alt_polyA_sites"] / 2
            )
            right_soft_clip_ok = (
                right_soft_clipping is not None
                and right_soft_clipping <= LRAA_Globals.config["max_soft_clip_at_PolyA"]
            )
        else:
            left_feature_type = PolyAsite
            left_max_dist = int(
                LRAA_Globals.config["max_dist_between_alt_polyA_sites"] / 2
            )
            left_soft_clip_ok = (
                left_soft_clipping is not None
                and left_soft_clipping <= LRAA_Globals.config["max_soft_clip_at_PolyA"]
            )
            right_feature_type = TSS
            right_max_dist = int(LRAA_Globals.config["max_dist_between_alt_TSS_sites"] / 2)
            right_soft_clip_ok = (
                right_soft_clipping is not None
                and right_soft_clipping <= LRAA_Globals.config["max_soft_clip_at_TSS"]
            )

        path = path.copy()

        if left_soft_clip_ok:
            left_feature = self._get_nearby_boundary_feature(
                left_boundary, left_feature_type, left_max_dist
            )
        else:
            left_feature = None

        if right_soft_clip_ok:
            right_feature = self._get_nearby_boundary_feature(
                right_boundary, right_feature_type, right_max_dist
            )
        else:
            right_feature = None

        if left_feature is not None and self._can_prepend_boundary_feature(
            left_feature, path
        ):
            left_feature_id = left_feature.get_id()
            if left_feature_id not in path:
                path.insert(0, left_feature_id)

        if right_feature is not None and self._can_append_boundary_feature(
            right_feature, path
        ):
            right_feature_id = right_feature.get_id()
            if right_feature_id not in path:
                path.append(right_feature_id)

        return path

    def _can_prepend_boundary_feature(self, feature_node, path):
        first_path_node = self._get_first_non_spacer_node(path)
        if first_path_node is None:
            return False
        return first_path_node in self._splice_graph.get_successors(feature_node)

    def _can_append_boundary_feature(self, feature_node, path):
        last_path_node = self._get_last_non_spacer_node(path)
        if last_path_node is None:
            return False
        return feature_node in self._splice_graph.get_successors(last_path_node)

    def _get_first_non_spacer_node(self, path):
        for node_id in path:
            if node_id != SPACER:
                return self._splice_graph.get_node_obj_via_id(node_id)
        return None

    def _get_last_non_spacer_node(self, path):
        for node_id in reversed(path):
            if node_id != SPACER:
                return self._splice_graph.get_node_obj_via_id(node_id)
        return None

    def _get_nearby_boundary_feature(self, boundary_coord, feature_type, max_dist):
        candidate_features = list()
        for node in self._splice_graph.get_overlapping_exon_segments(
            boundary_coord - max_dist, boundary_coord + max_dist
        ):
            if type(node) != feature_type:
                continue
            feature_coord, _ = node.get_coords()
            dist = abs(boundary_coord - feature_coord)
            if dist <= max_dist:
                candidate_features.append((dist, -node.get_read_support(), node))

        if not candidate_features:
            return None

        candidate_features.sort(key=lambda x: (x[0], x[1], x[2].get_id()))
        return candidate_features[0][2]

    def _get_intron_node_id(self, prev_segment, next_segment):

        intron_lend = prev_segment[1] + 1
        intron_rend = next_segment[0] - 1

        intron_obj = self._splice_graph.get_intron_node_obj(intron_lend, intron_rend)
        if intron_obj:
            return [intron_obj.get_id()]
        else:
            return None

    def _map_segment_to_graph_SINGLE(self, segment):

        contig_strand = self._splice_graph.get_contig_strand()

        overlapping_segments = self._splice_graph.get_overlapping_exon_segments(
            segment[0],
            segment[1],
            min_frac_feature_overlap=LRAA_Globals.config["min_feature_frac_overlap"],
        )

        if contig_strand == "+":
            overlapping_segments = sorted(
                overlapping_segments, key=lambda x: (x._lend, x._weight)
            )
        else:
            overlapping_segments = sorted(
                overlapping_segments, key=lambda x: (x._rend, x._weight)
            )

        path = list()
        for exon_segment in overlapping_segments:
            id = exon_segment.get_id()
            path.append(id)

        return path

    def _map_segment_to_graph_INITIAL(self, segment):

        path = list()

        contig_strand = self._splice_graph.get_contig_strand()

        overlapping_segments = self._splice_graph.get_overlapping_exon_segments(
            segment[0], segment[1]
        )

        if contig_strand == "+":
            overlapping_segments = sorted(
                overlapping_segments, key=lambda x: (x._lend, x._weight)
            )
        else:
            overlapping_segments = sorted(
                overlapping_segments, key=lambda x: (x._rend, x._weight)
            )

        # , min_frac_feature_overlap=LRAA_Globals.config['min_feature_frac_overlap'])

        for i, exon_segment in enumerate(overlapping_segments):
            # check for overlap and not extending beyond feature rend
            if not (
                (
                    segment[0] <= exon_segment._rend
                    and segment[1] >= exon_segment._lend
                    and exon_segment._rend <= segment[1]
                )
            ):

                continue

            # check amount of feature overlap if not splice-adjacent
            if exon_segment._rend == segment[1]:
                path.append(exon_segment.get_id())
            else:
                num_overlap_bases = Util_funcs.get_num_overlapping_bases(
                    [exon_segment._lend, exon_segment._rend], segment
                )
                feature_len = exon_segment._rend - exon_segment._lend + 1
                frac_feature_overlap = num_overlap_bases / feature_len
                if (
                    frac_feature_overlap
                    >= LRAA_Globals.config["min_feature_frac_overlap"]
                ):
                    path.append(exon_segment.get_id())

        return path

    def _map_segment_to_graph_TERMINAL(self, segment):

        path = list()

        contig_strand = self._splice_graph.get_contig_strand()

        overlapping_segments = self._splice_graph.get_overlapping_exon_segments(
            segment[0], segment[1]
        )

        if contig_strand == "+":
            overlapping_segments = sorted(
                overlapping_segments, key=lambda x: (x._lend, x._weight)
            )
        else:
            overlapping_segments = sorted(
                overlapping_segments, key=lambda x: (x._rend, x._weight)
            )

        for exon_segment in overlapping_segments:
            # check for overlap and not extending beyond feature rend
            if not (
                (
                    segment[0] <= exon_segment._rend
                    and segment[1] >= exon_segment._lend
                    and exon_segment._lend >= segment[0]
                )
            ):

                continue

                # check amount of feature overlap if not splice-adjacent
            if exon_segment._lend == segment[0]:
                path.append(exon_segment.get_id())
            else:
                num_overlap_bases = Util_funcs.get_num_overlapping_bases(
                    [exon_segment._lend, exon_segment._rend], segment
                )
                feature_len = exon_segment._rend - exon_segment._lend + 1
                frac_feature_overlap = num_overlap_bases / feature_len
                if (
                    frac_feature_overlap
                    >= LRAA_Globals.config["min_feature_frac_overlap"]
                ):
                    path.append(exon_segment.get_id())

        # logger.debug("segment {} maps to {}".format(segment, path))

        return path

    def _map_segment_to_graph_INTERNAL(self, segment):

        path = list()

        contig_strand = self._splice_graph.get_contig_strand()

        overlapping_segments = self._splice_graph.get_overlapping_exon_segments(
            segment[0],
            segment[1],
            min_frac_feature_overlap=LRAA_Globals.config["min_feature_frac_overlap"],
        )

        if contig_strand == "+":
            overlapping_segments = sorted(
                overlapping_segments, key=lambda x: (x._lend, x._weight)
            )
        else:
            overlapping_segments = sorted(
                overlapping_segments, key=lambda x: (x._rend, x._weight)
            )

        logger.log(LRAA_Globals.TRACE, "{} overlaps segments: {}".format(segment, overlapping_segments))

        for exon_segment in overlapping_segments:
            # check for overlap only  (prev: and not extending beyond feature rend)
            if segment[0] <= exon_segment._rend and segment[1] >= exon_segment._lend:
                # and
                # segment[0] <= exon_segment._lend and
                # exon_segment._rend <= segment[1]):

                path.append(exon_segment.get_id())

        logger.log(LRAA_Globals.TRACE, 
            "\t{} restricted to overlapping segments: {}".format(
                segment, overlapping_segments
            )
        )

        return path

    def _remove_stutters(self, path):

        new_path = list()

        for i, node_id in enumerate(path):
            if node_id != SPACER:
                if len(new_path) == 0:
                    new_path.append(node_id)
                elif new_path[-1] != SPACER:
                    if new_path[-1] != node_id:
                        new_path.append(node_id)
                elif (
                    new_path[-1] == SPACER
                    and len(new_path) > 1
                    and new_path[-2] != node_id
                ):
                    new_path.append(node_id)
            # it is a spacer
            elif len(new_path) > 0:
                if new_path[-1] != SPACER:
                    new_path.append(SPACER)

        new_path = Simple_path_utils.trim_terminal_spacers(new_path)

        if new_path != path:
            logger.debug("{} -> {}".format(path, new_path))

        return new_path

    def _try_easy_fill_spacers(self, path):

        return Simple_path_utils.try_fill_spacers_via_splicegraph(
            self._splice_graph, path
        )

    def _build_trellis(self, mpg_component, mpg_token):

        logger.debug("-building trellis for {}".format(mpg_token))

        mpg = self._multipath_graph

        nodes = sorted(
            mpg_component,
            key=lambda x: (
                x._lend,
                x._rend,
                x.get_left_boundary_sort_weight(),
                x.get_right_boundary_sort_weight(),
            ),
        )

        # init the pasa vertex list

        pasa_vertices = list()

        for node in nodes:
            pasa_vertex = Vertex(node)
            pasa_vertices.append(pasa_vertex)

        for i in range(1, len(pasa_vertices)):
            pv_i = pasa_vertices[i]

            for j in range(i - 1, -1, -1):
                pv_j = pasa_vertices[j]

                if mpg.has_edge(
                    pv_j.get_multipath_graph_node(), pv_i.get_multipath_graph_node()
                ):
                    pv_i.add_highest_scoring_path_extension(pv_j)

        return pasa_vertices

    def _retrieve_best_transcript(self, pasa_vertices):

        best_scoring_path = None
        best_score = 0

        for pasa_vertex in pasa_vertices:

            scored_paths = pasa_vertex.get_fromPaths()
            for scored_path in scored_paths:
                if scored_path.get_score() > best_score:
                    best_score = scored_path.get_score()
                    best_scoring_path = scored_path

        logger.debug(
            "-retrieved best transcript path {} with score: {}".format(
                best_scoring_path, best_score
            )
        )

        return best_scoring_path

    def _retrieve_all_scored_paths(self, pasa_vertices):

        all_scored_paths = list()

        for pasa_vertex in pasa_vertices:
            these_scored_paths = pasa_vertex.get_fromPaths()
            all_scored_paths.extend(these_scored_paths)

        return all_scored_paths

    def _decrement_transcript_path_vertices(self, transcript_path, pasa_vertices):

        logger.debug("_decrement_transcript_path_vertices")

        assert type(transcript_path) == Scored_path

        # examine all pasa vertices that are contained and compatible with the transcript_path
        mpgn_list = list()

        transcript_path_multipath_obj = transcript_path.get_multiPath_obj()

        mpgns_not_compatible = list()

        for pasa_vertex in pasa_vertices:
            mpgn = pasa_vertex.get_multipath_graph_node()
            other_multipath_obj = mpgn.get_multiPathObj()
            if transcript_path_multipath_obj.is_overlapping_contained_and_compatible(
                other_multipath_obj
            ):
                mpgn_list.append(mpgn)
            else:
                mpgns_not_compatible.append(mpgn)

        logger.debug(
            "mpgns found compatible with transcript path: {} include {}".format(
                transcript_path_multipath_obj, mpgn_list
            )
        )
        logger.debug("mpgns found INcomptable are: {}".format(mpgns_not_compatible))

        def recursive_reweight(mpgn):
            if mpgn.get_reweighted_flag() is False:
                mpgn.set_weight(0.000001)
                for contained_mpgn in mpgn.get_containments():
                    recursive_reweight(contained_mpgn)

        for mpgn in mpgn_list:
            logger.debug("_decrement: {}".format(mpgn))
            recursive_reweight(mpgn)

        ## //TODO: //FIXME  why vertex path incompatible but still part of transcript path?

        for mpgn in transcript_path.get_path_mpgn_list():
            recursive_reweight(mpgn)

        return

    def _rescore_transcript_paths(self, pasa_vertices):

        for pasa_vertex in pasa_vertices:
            pasa_vertex.rescore_fromPaths()

        return

    def _write_all_scored_paths_to_file(
        self, component_counter, round_iter, mpg_token, pasa_vertices
    ):

        outdirname = "__all_scored_paths"

        if not os.path.exists(outdirname):
            os.makedirs(outdirname)

        outputfilename = "{}/scored_paths.{}.R{}.gtf".format(
            outdirname, mpg_token, round_iter
        )

        ofh = open(outputfilename, "a")

        for pasa_vertex in pasa_vertices:
            print("## pasa vertex:", file=ofh)
            print(pasa_vertex.describe_pasa_vertex(), file=ofh)
            from_paths = pasa_vertex.get_fromPaths()
            for from_path in from_paths:
                trans_obj = from_path.toTranscript()
                trans_obj.add_meta("score", from_path.get_score())
                gtf = trans_obj.to_GTF_format(include_TPM=False)
                ofh.write(gtf + "\n")
            print("", file=ofh)  # spacer"

        ofh.close()

        return

    def _write_best_score_path_info_to_file(
        self, transcript_path, round_iter, mpg_token
    ):

        outdirname = "__selected_best_scored_paths"

        if not os.path.exists(outdirname):
            try:
                os.makedirs(outdirname)
                # ignore race condition across multiple threads.
            except:
                pass

        outputfilename = "{}/selected_best_path.{}.R{}.gtf".format(
            outdirname, mpg_token, round_iter
        )

        with open(outputfilename, "a") as ofh:
            print("Transcript path: " + str(transcript_path), file=ofh)

    def get_splice_graph(self):
        return self._splice_graph

    def _validate_pairwise_incompatibilities(self, pasa_scored_paths):

        if len(pasa_scored_paths) < 2:
            return

        # If assembly is restricted to collapse, proactively prune contained/duplicate paths
        # instead of raising. This restores pre-refactor behavior where nested paths were
        # collapsed, not treated as a hard error.
        if LRAA_Globals.config.get("restrict_asm_to_collapse", False):
            # Deduplicate identical simple paths, keeping the higher-scored instance
            token_to_idx = dict()
            keep = [True] * len(pasa_scored_paths)
            for idx, spath in enumerate(pasa_scored_paths):
                sp = spath.get_multiPath_obj().get_simple_path()
                token = "^".join(sp)
                prev_idx = token_to_idx.get(token)
                if prev_idx is None:
                    token_to_idx[token] = idx
                else:
                    # keep the higher score, drop the other
                    if pasa_scored_paths[idx].get_score() > pasa_scored_paths[prev_idx].get_score():
                        keep[prev_idx] = False
                        token_to_idx[token] = idx
                    else:
                        keep[idx] = False

            # Prune strictly contained paths (spacer-aware). Prefer keeping the longer path.
            sg = self.get_splice_graph()
            for i in range(len(pasa_scored_paths)):
                if not keep[i]:
                    continue
                sp_A = pasa_scored_paths[i].get_multiPath_obj().get_simple_path()
                for j in range(len(pasa_scored_paths)):
                    if i == j or not keep[j]:
                        continue
                    sp_B = pasa_scored_paths[j].get_multiPath_obj().get_simple_path()

                    # If A contains B, drop B; if B contains A, drop A.
                    if Simple_path_utils.simple_path_A_contains_and_compatible_with_simple_path_B_spacer_aware_both_paths(
                        sg, sp_A, sp_B
                    ) and sp_A != sp_B:
                        keep[j] = False
                    elif Simple_path_utils.simple_path_A_contains_and_compatible_with_simple_path_B_spacer_aware_both_paths(
                        sg, sp_B, sp_A
                    ) and sp_A != sp_B:
                        keep[i] = False
                        break

            # Apply pruning in-place if anything changed
            if not all(keep):
                new_list = [p for k, p in enumerate(pasa_scored_paths) if keep[k]]
                pasa_scored_paths.clear()
                pasa_scored_paths.extend(new_list)
            return

        # Otherwise, treat overlapping and compatible final paths as a hard error (unchanged).
        # With chain_requires_shared_intron, only paths sharing an intron could have been
        # chained, so only those must have been assembled together.
        require_shared_intron = LRAA_Globals.config.get("chain_requires_shared_intron", False)
        for i in range(1, len(pasa_scored_paths)):
            mp_A = pasa_scored_paths[i].get_multiPath_obj()
            sp_A = mp_A.get_simple_path()
            sg = mp_A.get_splice_graph()

            for j in range(i - 1, -1, -1):
                mp_B = pasa_scored_paths[j].get_multiPath_obj()
                sp_B = mp_B.get_simple_path()

                if require_shared_intron and not any(
                    n.startswith("I:") and n in sp_B for n in sp_A
                ):
                    continue

                if Simple_path_utils.simple_paths_overlap_and_compatible_spacer_aware_both_paths(
                    sg, sp_A, sp_B
                ):
                    raise RuntimeError(
                        "\n\n\n##****************************************************************************\n"
                        + "Error, final paths:\n{} and \n{}\noverlap and are compatible - should have gotten assembled together".format(
                            pasa_scored_paths[i], pasa_scored_paths[j]
                        )
                        + "\n##***************************************************************************************\n\n"
                    )

        return

    def _incorporate_transcripts_into_mp_counter(
        self, mp_counter, input_transcripts, bam_file
    ):

        ## if bam_file is None, then working in LRAA transcript merge-only mode.
        ## and should treat each input transcript like it's supported by reads in par with TPM value.

        for input_transcript in input_transcripts:
            simple_path = input_transcript.get_simple_path()
            if bam_file is not None:
                mp = MultiPath(
                    self._splice_graph,
                    [simple_path],
                    read_types={"reftranscript"},
                    read_names={
                        "reftranscript:" + input_transcript.get_transcript_id()
                    },
                )
                ref_exons = input_transcript.get_exon_segments()
                if ref_exons:
                    self._reftranscript_5p_end[
                        "reftranscript:" + input_transcript.get_transcript_id()
                    ] = (
                        ref_exons[0][0]
                        if input_transcript.get_strand() == "+"
                        else ref_exons[-1][1]
                    )

                # Record the synthetic read IDs so path scoring can ignore them. Only
                # in discovery, where a reference template stands in for reads that may
                # or may not exist. Merge mode has no real reads at all: its fake reads
                # carry the per-model weight and are the only evidence there, so
                # discounting them would score every path zero and merge nothing.
                try:
                    LRAA_Globals.SYNTHETIC_READ_IDS.update(mp.get_read_ids())
                except Exception:
                    pass
            else:
                # transcript-merge mode: synthesize provenance-aware fake reads.
                # Weight (k) is the novel-isoform read floor. An input GTF's TPM is a
                # rate against a library this run never measured, so it is no longer
                # consulted to weight a synthesized read.
                k = LRAA_Globals.config["min_reads_novel_isoform"]

                # Extract provenance
                try:
                    meta = input_transcript.get_meta()
                except Exception:
                    meta = {}
                src_basename = meta.get("source_gtf", "unknown")
                src_tid = input_transcript.get_transcript_id()
                # Flags based on annotated features if available (fallback to generic has_* if not annotated)
                has_TSS = False
                has_PolyA = False
                try:
                    has_TSS = bool(input_transcript.has_source_annotated_TSS())
                    has_PolyA = bool(input_transcript.has_source_annotated_PolyA())
                except Exception:
                    try:
                        has_TSS = bool(input_transcript.has_TSS())
                        has_PolyA = bool(input_transcript.has_PolyA())
                    except Exception:
                        has_TSS = False
                        has_PolyA = False

                flags = []
                if has_TSS:
                    flags.append("TSS")
                if has_PolyA:
                    flags.append("PolyA")
                flags_str = ",".join(flags) if flags else "-"

                # sanitize tokens (avoid spaces or separators)
                def _sanitize(tok):
                    try:
                        tok = str(tok)
                        return re.sub(r"[\s|=]", "_", tok)
                    except Exception:
                        return "unknown"

                src_basename = _sanitize(src_basename)
                src_tid = _sanitize(src_tid)

                # The source model's ends travel in the name, for merge_end_rule_from_sources.
                src_lend, src_rend = input_transcript.get_coords()
                span_suffix = f"|span={src_lend}-{src_rend}"

                # Create k distinct fake read names to preserve scoring parity, each carrying n=k
                fake_read_names = set(
                    [
                        f"fake_for_merge|src={src_basename}|tid={src_tid}|flags={flags_str}|n={k}|uid={i}{span_suffix}"
                        for i in range(1, k + 1)
                    ]
                )

                mp = MultiPath(
                    self._splice_graph,
                    [simple_path],
                    read_types={"fake_for_merge"},
                    read_names=fake_read_names,
                )
            mp_counter.add(mp)

        return

    def assign_reference_transcript_provenance(
        self, draft_transcripts, reference_transcripts
    ):
        """Record reference models structurally contained in each draft isoform.

        Both collections must already be mapped successfully to this LRAA
        instance's splice graph. Reference TSS and PolyA nodes are excluded so
        provenance reflects exon-intron structure rather than terminal labels.
        """

        contig_strand = self._splice_graph.get_contig_strand()
        references_by_first_node = defaultdict(list)

        for reference in reference_transcripts:
            reference_path, _, _ = SPU.trim_TSS_and_PolyA(
                reference.get_simple_path(), contig_strand
            )
            if not reference_path:
                logger.warning(
                    "Skipping reference transcript %s with no structural path after terminal-boundary trimming",
                    reference.get_transcript_id(),
                )
                continue
            if any(
                isinstance(node_id, str)
                and (node_id.startswith("TSS:") or node_id.startswith("POLYA:"))
                for node_id in reference_path
            ):
                logger.warning(
                    "Skipping reference transcript %s with an internal TSS/PolyA node in path %s",
                    reference.get_transcript_id(),
                    reference_path,
                )
                continue
            references_by_first_node[reference_path[0]].append(
                (reference.get_transcript_id(), reference_path)
            )

        num_matches = 0
        for draft in draft_transcripts:
            draft_path = draft.get_simple_path()
            matching_reference_ids = set()
            for node_id in dict.fromkeys(draft_path):
                for reference_id, reference_path in references_by_first_node.get(
                    node_id, ()
                ):
                    if SPU.path_A_contains_path_B(draft_path, reference_path):
                        matching_reference_ids.add(reference_id)

            draft.set_source_reference_transcript_ids(matching_reference_ids)
            num_matches += len(matching_reference_ids)

        logger.info(
            "[%s%s] assigned %d source-reference matches across %d draft isoforms",
            self._splice_graph.get_contig_acc(),
            contig_strand,
            num_matches,
            len(draft_transcripts),
        )

        return

    @classmethod
    def differentiate_known_vs_novel_isoforms(
        cls, transcripts, reference_splice_hashes=None
    ):
        """Set novelty flag on transcripts based on splice pattern (introns) only.

        Rationale: We want only transcripts whose splice pattern exactly matches one
        provided among the reference input transcripts (and that are spliced) to be
        treated as known. All others, including ME/SE-derived isoforms (even if they
        may share some multipath evidence with references) are considered novel and
        subjected to min_reads_novel_isoform filtering. Mono-exonic transcripts are
        always classified as novel here per user guidance (restriction to spliced).
        """

        if reference_splice_hashes is not None and not isinstance(
            reference_splice_hashes, set
        ):
            reference_splice_hashes = set(reference_splice_hashes)

        for transcript in transcripts:
            if transcript.has_introns() and reference_splice_hashes is not None:
                splice_hash = Util_funcs.get_hash_code(transcript.get_introns_string())
                if splice_hash in reference_splice_hashes:
                    transcript.set_has_novel_splice_pattern(False)
                    continue
            # default novel
            transcript.set_has_novel_splice_pattern(True)
