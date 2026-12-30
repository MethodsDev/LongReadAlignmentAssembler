#!/usr/bin/env python3
# encoding: utf-8

import sys, os, re, time
import bisect
import subprocess
import logging
import string
import pysam
from collections import defaultdict
import networkx as nx
import intervaltree as itree
from GenomeFeature import *
from Pretty_alignment_manager import Pretty_alignment_manager
import LRAA_Globals
import Util_funcs
import JunctionQuality
import SiteClusters
import SEGraphRules
import statistics
from TSS_cap_calibration import cap_call, genomic_G_run_at_start


def _cap_counter_key(key):
    """(run, absorb, spliced) from a TSS_cap_counter key; a (run, spliced) key (no
    absorbable G's recorded) reads as absorb 0."""
    if len(key) == 2:
        return key[0], 0, key[1]
    return key

logger = logging.getLogger(__name__)


def _describe_transcript(transcript):
    """Best-effort identifier for a reference transcript in a diagnostic.

    Used when the transcript is already known to be malformed, so its id accessor may
    fail too; the fallback keeps the WARNING informative instead of replacing it with a
    second exception.
    """

    try:
        return str(transcript.get_transcript_id())
    except Exception:
        return "<unidentifiable {}>".format(type(transcript).__name__)


class Splice_graph:

    # ---------------
    # class variables
    # ---------------

    _read_aln_gap_merge_int = 10  ## internal alignment gap merging
    _inter_exon_segment_merge_dist = 50  ## unbranched exon segments within this range get merged into single segments.
    _max_genomic_contig_length = 1e10

    # noise filtering params
    # default tuned for LowFi (e.g., ONT); HiFi mode overrides via init_sg_params
    _min_alt_splice_freq = 0.03
    _min_alt_unspliced_freq = 0.20
    _max_intron_length_for_exon_segment_filtering = 10000
    _min_intron_support = 2

    _remove_unspliced_introns = False  # True

    def __init__(self):

        # ------------------
        # instance variables
        # self._alignments_bam_filename = ""

        self._contig_acc = ""
        self._contig_strand = None
        self._contig_seq_str = ""
        self._contig_len = 0

        # Which graph this instance is: "ME", "SE", or None for an unrestricted build.
        # build_splice_graph_for_contig sets it from its parameter, but the attribute is
        # established HERE so that code reached without going through that method -- a
        # bare Splice_graph() driving _incorporate_PolyA_objects directly, as the
        # internal-priming tests do -- sees a defined value rather than raising.
        # _polyA_priming_rejection_applies consults it, and an unrestricted build must
        # behave as the spliced graph does: reject.
        self._restrict_splice_type = None

        self._contig_base_cov = list()

        self._splice_graph = None  # becomes networkx digraph TODO://rename this var as confusing when using _splice_graph as this obj in other modules

        self._node_id_to_node = dict()
        self._itree_exon_segments = (
            None  # itree.IntervalTree() # stores Exon, TSS, and PolyAsite objects
        )

        self._intron_objs = dict()  # "lend:rend" => intron_obj
        self._itree_introns = None  # itree.IntervalTree()

        # (lend, rend) -> reads clean at that junction (JunctionQuality.py); None when
        # junction-quality pruning is off or not applicable (quant mode, no reads)
        self._intron_clean_read_counts = None

        # Read-derived junctions declined by the splice-motif check, kept as distinct
        # coordinate pairs so a locus rendered unrepresentable can be diagnosed.
        self._junctions_rejected_wrong_strand = set()
        self._junctions_rejected_no_motif = set()

        ## connected components (genes)
        self._components = list()  # ordered list of graph components
        self._node_id_to_component = dict()  # node_id -> component index

        self._TSS_objs = list()  # TSS objects
        self._PolyA_objs = list()  # PolyA site objects

        self._input_transcript_lend_boundaries = set()
        self._input_transcript_rend_boundaries = set()
        self._input_transcript_exon_coords_itree = itree.IntervalTree()
        self._quant_mode = False  # set per build
        # (lend, rend) => weighted reads of the best supported intron chain with it
        self._intron_best_chain_support = dict()

        self._input_transcripts_introns = dict()  # "lend:rend" => intron_obj

        # combined_graph_reuse_ME_graph: ids of the TSS/PolyA nodes that came from the SE
        # pass only (layer_in_models). A spliced path never ends on one of them
        # (LRAA._map_read_to_graph). Empty in every other graph.
        self._SE_only_site_ids = set()
        # combined_graph_reuse_ME_graph: SE-pass PolyA sites a spliced model may end on
        # after all (endorsed in layer_in_models; never in _SE_only_site_ids)
        self._SE_site_endorsed_ids = set()

        return

    @classmethod
    def init_sg_params(cls, params):
        cls._read_aln_gap_merge_int = params[
            "read_aln_gap_merge_int"
        ]  ## internal alignment gap merging
        cls._inter_exon_segment_merge_dist = params[
            "inter_exon_segment_merge_dist"
        ]  ## unbranched exon segments within this range get merged into single segments.
        cls._max_genomic_contig_length = params["max_genomic_contig_length"]

        # noise filtering params
        cls._min_alt_splice_freq = params["min_alt_splice_freq"]
        cls._min_alt_unspliced_freq = params["min_alt_unspliced_freq"]
        cls._max_intron_length_for_exon_segment_filtering = params[
            "max_intron_length_for_exon_segment_filtering"
        ]
        cls._min_intron_support = params["min_intron_support"]

        cls._remove_unspliced_introns = params["remove_unspliced_introns"]

    def get_contig_acc(self):
        return self._contig_acc

    def get_contig_strand(self):
        return self._contig_strand

    def canonical_simple_path(self, simple_path):
        """A simple path rendered so it can be compared across separate runs.

        Node ids are process-global counters (GenomeFeature: E:n, I:n, TSS:n, POLYA:n),
        so the same feature gets a different id in a different invocation -- exactly the
        drift that makes multipath ids unusable across runs. Substituting the feature's
        type and genomic coordinates makes the path a property of the graph's content
        rather than of the order its nodes happened to be created in.

        Raises on an unresolvable node rather than falling back to its id: a key that is
        canonical for most paths and raw for a few is worse than no key at all, because
        the mismatches look like genuine misses.

        Every coordinate is rendered, not just the outer pair. Reducing a feature to its
        span would let two nodes of one type sharing outer boundaries but differing inside
        render identically, and a colliding key produces false matches -- which look like
        agreement rather than like error.
        """
        parts = []
        for node_id in simple_path:
            if node_id == LRAA_Globals.SPACER:
                parts.append("?")
                continue
            coords = self.get_node_obj_via_id(node_id).get_coords()
            kind = str(node_id).split(":", 1)[0]
            parts.append("{}:{}".format(kind, "-".join(str(c) for c in coords)))
        return "{}{}|{}".format(self._contig_acc, self._contig_strand, ",".join(parts))

    def set_read_aln_gap_merge(self, read_aln_gap_merge_int):

        self._read_aln_gap_merge_int = read_aln_gap_merge_int

        return

    def get_intron_node_obj(self, intron_lend, intron_rend):

        intron_token = "{}:{}".format(intron_lend, intron_rend)

        if intron_token in self._intron_objs:
            return self._intron_objs[intron_token]

        return None

    def get_node_obj_via_id(self, node_id):

        if node_id not in self._node_id_to_node:
            raise RuntimeError(
                "Error, node_id: {} not recognized in splice graph".format(node_id)
            )

        return self._node_id_to_node[node_id]

    def get_successors(self, node):
        return list(self._splice_graph.successors(node))

    def get_predecessors(self, node):
        return list(self._splice_graph.predecessors(node))

    def get_overlapping_exon_segments(
        self, range_lend, range_rend, min_frac_feature_overlap=0.0
    ):

        overlapping_exon_segments = list()
        tracing = logger.isEnabledFor(LRAA_Globals.TRACE)

        for overlapping_interval in self._itree_exon_segments[
            range_lend : range_rend + 1
        ]:

            node = overlapping_interval.data
            lend, rend = node.get_coords()
            feature_len = rend - lend + 1

            if lend <= range_rend and rend >= range_lend:
                # require substantial feature overlap

                if min_frac_feature_overlap > 0:
                    coords = sorted([lend, rend, range_lend, range_rend])
                    overlap_len = coords[2] - coords[1] + 1
                    frac_feature_len_overlap = overlap_len / feature_len

                    target_range_len = range_rend - range_lend + 1
                    frac_target_range_len_overlap = overlap_len / target_range_len

                    if tracing:
                        logger.log(LRAA_Globals.TRACE, 
                            "\t\tRange {}-{} overlaps {}, overlap_len = {}, frac_feature_overlap = {:.3f}, frac_range_overlap = {:.3f}".format(
                                range_lend,
                                range_rend,
                                node,
                                overlap_len,
                                frac_feature_len_overlap,
                                frac_target_range_len_overlap,
                            )
                        )

                    if (
                        frac_feature_len_overlap >= min_frac_feature_overlap
                        or frac_target_range_len_overlap >= min_frac_feature_overlap
                    ):  # LRAA_Globals.config['min_feature_frac_overlap']:
                        overlapping_exon_segments.append(node)

                else:
                    overlapping_exon_segments.append(node)

        return overlapping_exon_segments

    def get_overlapping_introns(self, lend, rend):

        overlapping_introns = list()

        for overlapping_intron_interval in self._itree_introns[lend : rend + 1]:
            overlapping_introns.append(overlapping_intron_interval.data)

        return overlapping_introns

    def get_intron_coords(self):
        """Sorted (lend, rend) of every intron reachable through get_overlapping_introns.

        Read from the interval tree rather than from self._intron_objs, so that this is
        the read surface of get_overlapping_introns rather than a second view of it that
        could drift. Pretty_alignment_manager digests this to name the graph that a
        cached corrected alignment was corrected against.
        """
        if self._itree_introns is None:
            return []
        return sorted(
            (interval.begin, interval.end - 1) for interval in self._itree_introns
        )

    def build_splice_graph_for_contig(
        self,
        contig_acc,
        contig_strand,
        contig_seq_str,
        alignments_bam_file,
        region_lend,
        region_rend,
        input_transcripts=None,
        quant_mode=False,
        restrict_splice_type=None,
        SE_read_encapsulation_mask=None,
        # LAST, always: a new parameter inserted before an existing one silently
        # rebinds any positional caller.  quant_mode used to sit here, so a caller
        # passing it positionally got quant_mode=False and its transcripts treated as
        # a reference set.  Additions to this signature go on the end.
        reference_transcripts=None,
        # combined_graph_fixed_sites: {"TSS": [TSS objs], "POLYA": [PolyAsite objs]} from
        # the ME/SE graphs. Given, this build takes them as its sites -- no read-based
        # site calling, no site filtering -- and recounts their read support.
        fixed_sites=None,
    ):

        self._fixed_sites = fixed_sites

        # the graph pass's read set, for SiteClusters.count_exact (cell-type aware site
        # pruning counts full-bam reads under the same split)
        self._restrict_splice_type = restrict_splice_type
        self._SE_read_encapsulation_mask = SE_read_encapsulation_mask

        # allow single BAM path or a list/tuple of BAM paths for accumulation
        bam_files = None
        if alignments_bam_file is None:
            bam_files = []
        elif isinstance(alignments_bam_file, (list, tuple)):
            bam_files = list(alignments_bam_file)
        else:
            bam_files = [alignments_bam_file]

        if len(bam_files) == 1:
            logger.info(
                f"[{contig_acc}{contig_strand}] creating splice graph leveraging bam {bam_files[0]}"
            )
        else:
            logger.info(
                f"[{contig_acc}{contig_strand}] creating splice graph leveraging {len(bam_files)} bam files ({','.join([os.path.basename(str(x)) for x in bam_files])})"
            )

        self._contig_acc = contig_acc
        self._contig_strand = contig_strand
        self._contig_seq_str = contig_seq_str
        self._contig_seq_len = len(contig_seq_str)
        self._region_lend = region_lend
        self._region_rend = region_rend
        self._restrict_splice_type = restrict_splice_type
        self._quant_mode = quant_mode
        self._intron_best_chain_support = dict()

        ## do the work:

        self._initialize_contig_coverage()  # populates self._contig_base_cov

        ##---------------------------------------------------
        ## intron extraction and exonic base coverage defined.
        # -requires min intron-supporting reads
        # -excludes introns w/ heavily unbalanced splice site support (via Splice_graph._min_alt_splice_freq setting)
        # - stores intron objs in self._intron_objs
        # - base coverage incremented under self._contig_base_cov
        # - defines and stores TSS and PolyA objects

        # Trusted 3' ends must be known BEFORE reads are processed, because the
        # internal-priming veto fires during read-derived PolyA identification inside
        # _populate_exon_coverage_and_extract_introns -- which runs before
        # _integrate_input_transcript_structures folds the annotation in.  As of v0.43.0
        # the reprieve set comes ONLY from --polyA_known (a trusted cleavage-site file),
        # never from the --gtf structural guide: a guide terminus is not cleavage-
        # validated, and letting one endorse itself was circular -- an A-rich vertex whose
        # coordinate reached a reconstruction's terminus would waive the veto on that same
        # vertex at the next build.  reference_transcripts is passed for signature
        # stability but ignored (see _collect_reference_three_prime_ends).
        self._reference_three_prime_ends = self._collect_reference_three_prime_ends(
            reference_transcripts, contig_strand
        )

        # set per build by the read pass (_assign_TSS_cap_counts); never carried over
        self._TSS_cap_active = False

        # guide 5' ends, for require_cap_for_new_TSS; needed by the read pass, which
        # runs before the guide is folded in below. An LRAA gtf as the guide carries the
        # TSS attribute on every model, and only its TSS "True" ends count: a model
        # without one starts at a read extent, often a 5' truncation point. A gtf without
        # the attribute (a reference annotation) vouches for all its 5' ends.
        self._guide_TSS_positions = sorted(
            {
                (t.get_coords()[0] if contig_strand == "+" else t.get_coords()[1])
                for t in (input_transcripts or [])
                if t.get_strand() == contig_strand
                and (
                    getattr(t, "_imported_has_TSS", None) is True
                    or "TSS" not in (t.get_meta() or {})
                )
            }
        ) if not quant_mode else []

        # guide introns minus guide exons (merged spans), for
        # ME_graph_unspliced_ends_require_spliced_end = "in_introns"; needed by the read
        # pass, which runs before the guide is folded in below.
        self._guide_intronic_spans = (
            self._guide_intronic_only_spans(input_transcripts, contig_strand)
            if not quant_mode and restrict_splice_type == "ME"
            else []
        )

        if bam_files:
            # accumulate coverage/intron/TSS/PolyA evidence across all bam inputs
            for bamf in bam_files:
                if bamf is None:
                    continue
                self._populate_exon_coverage_and_extract_introns(
                    bamf,
                    contig_acc,
                    contig_strand,
                    quant_mode,
                    restrict_splice_type,
                    SE_read_encapsulation_mask,
                )

        # Junction quality: reads clean at each junction, for _prune_unclean_introns.
        # Discovery only; a quant-only graph keeps the introns of its models.
        self._intron_clean_read_counts = None
        read_bams = [b for b in bam_files if b is not None]
        if (
            not quant_mode
            and read_bams
            and LRAA_Globals.config["junction_clean_min_reads"] > 0
        ):
            self._intron_clean_read_counts = (
                JunctionQuality.count_clean_reads_per_intron(
                    read_bams,
                    contig_acc,
                    contig_strand,
                    self._contig_seq_str,
                    LRAA_Globals.config["junction_clean_window"],
                    region_lend=self._region_lend,
                    region_rend=self._region_rend,
                )
            )

        # Intronic background subtraction -- SE graph only, before segmentation.
        # Runs BEFORE _integrate_input_transcript_structures so the annotation's own
        # coverage contribution is not decremented, and before _build_draft_splice_graph
        # so the segmentation sees the corrected array.
        if (
            restrict_splice_type == "SE"
            and LRAA_Globals.config.get("SE_subtract_intronic_background", True)
            and SE_read_encapsulation_mask
        ):
            # the depth as sequenced: SEGraphRules compares the reads that end at a site
            # with those that reach it
            self._raw_base_cov = self._contig_base_cov.copy()
            self._subtract_intronic_background(
                SE_read_encapsulation_mask, contig_acc, contig_strand
            )

        # incorporate guide structures if provided
        if input_transcripts:
            self._integrate_input_transcript_structures(
                input_transcripts, contig_acc, contig_strand, quant_mode
            )

        ##--------------------------------------------------------------------------------
        # initializes self._splice_graph
        # -defines exons by segmenting genomic coverage based on intron splice coordinates
        # - constructs self._splice_graph as nx.DiGraph()
        self._build_draft_splice_graph()

        if self.is_empty():
            return None

        if LRAA_Globals.DEBUG:
            self.write_intron_exon_splice_graph_bed_files("__prefilter_r2", pad=0)
            self.describe_graph("__prefilter_r2.graph")

        # Optional detailed counts before connected component discovery
        if LRAA_Globals.config.get("log_splice_graph_debug_counts", True):
            try:
                num_nodes = self._splice_graph.number_of_nodes()
                num_edges = self._splice_graph.number_of_edges()
                logger.info(
                    f"[{contig_acc}{contig_strand}] splice-graph stats pre-components: nodes={num_nodes} edges={num_edges} introns={sum(1 for n in self._splice_graph if type(n)==Intron)} exons={sum(1 for n in self._splice_graph if type(n)==Exon)} TSS={len(self._TSS_objs)} PolyA={len(self._PolyA_objs)}"
                )
            except Exception:
                pass

        ##----------------------------------------------
        ## Refine the splice graph
        ## removes exon segments, not introns, also removes unspliced introns if Splice_graph._remove_unspliced_introns flag is set.

        if not quant_mode:
            self._prune_lowly_expressed_intron_overlapping_exon_segments()

        self._merge_neighboring_proximal_unbranched_exon_segments()

        if Splice_graph._remove_unspliced_introns and not quant_mode:
            self._prune_unspliced_introns()

        self._prune_low_support_introns()

        self._prune_disconnected_introns()

        self._merge_neighboring_proximal_unbranched_exon_segments()

        # populates self._itree_exon_segments for overlap queries
        self._finalize_splice_graph()

        ## incorporate TSS and PolyA features (only when enabled)
        if LRAA_Globals.config["infer_TSS"] and len(self._TSS_objs) > 0:
            self._incorporate_TSS()

        if LRAA_Globals.config["infer_PolyA"] and len(self._PolyA_objs) > 0:
            self._incorporate_PolyAsites()

        self._finalize_splice_graph()  # do again after TSS and PolyA integration

        if LRAA_Globals.DEBUG:
            self.write_intron_exon_splice_graph_bed_files("__prefilter_r2", pad=0)
            self.describe_graph("__prefilter_r2.graph")
        # Filtering boundary features requires component-local support totals.
        if getattr(self, "_fixed_sites", None) is not None:
            # combined_graph_fixed_sites: the sites were judged in the graph they came
            # from; this build does not judge them again.
            self._merge_neighboring_proximal_unbranched_exon_segments()

        elif len(self._TSS_objs) > 0 or len(self._PolyA_objs) > 0:
            connected_components = self._discover_connected_components_with_progress(
                contig_acc, contig_strand
            )

            for connected_component in connected_components:
                if len(self._TSS_objs) > 0:
                    self._eliminate_low_support_TSS(connected_component)
                if len(self._PolyA_objs) > 0:
                    self._eliminate_low_support_PolyA(connected_component)

            self._merge_neighboring_proximal_unbranched_exon_segments()

            if LRAA_Globals.DEBUG:
                self.write_intron_exon_splice_graph_bed_files("__prefilter_r3", pad=0)
                self.describe_graph("__prefilter_r3.graph")

        self._prune_exon_spurs_at_introns()
        self._finalize_splice_graph()
        connected_components = self._discover_connected_components_with_progress(
            contig_acc, contig_strand, stage_label="final"
        )
        if LRAA_Globals.DEBUG:
            self.write_intron_exon_splice_graph_bed_files("__final_graph", pad=0)
            self.describe_graph("__final.graph")
            append_log_file("__TSS_info.bed", self._TSS_objs)
            append_log_file("__PolyAsite_info.bed", self._PolyA_objs)

        self._components = connected_components
        self._assign_nodes_to_components_with_progress(contig_acc, contig_strand)

        return self._splice_graph

    def _node_has_successors(self, node):

        if len(list(self._splice_graph.successors(node))) > 0:
            return True
        else:
            return False

    def _node_has_predecessors(self, node):

        if len(list(self._splice_graph.predecessors(node))) > 0:
            return True
        else:
            return False

    def _get_exon_and_intron_nodes(self):

        intron_objs = list()
        exon_segment_objs = list()

        for node in self._splice_graph:
            if type(node) == Intron:
                intron_objs.append(node)
            elif type(node) == Exon:
                exon_segment_objs.append(node)
            elif type(node) in (TSS, PolyAsite):
                pass

            else:
                raise RuntimeError(
                    "Error, not identifying node: {} as Exon or Intron type - instead {} ".format(
                        node, type(node)
                    )
                )

        exon_segment_objs = sorted(exon_segment_objs, key=lambda x: x._lend)
        intron_objs = sorted(intron_objs, key=lambda x: x._lend)

        return (exon_segment_objs, intron_objs)

    def _subtract_intronic_background(
        self, ME_transcripts, contig_acc, contig_strand
    ):
        """Remove the intronic coverage floor before the SE graph is segmented.

        Mono-exonic coverage inside introns has a substantial, near-uniform floor:
        measured on chr20/chr22 PBMC data, ~2 reads deep at the median intronic base,
        with 491k/465k monoexonic reads lying wholly outside annotated exons. Segmenting
        that directly makes neighbouring real features fuse into one smeared exon
        segment, which is where single-exon boundaries come from.

        Scope is deliberately narrow:
          - SE graph only. The ME graph is untouched.
          - Only bases that are INTRONIC in the ME transcript set and exonic in none of
            them, so nothing the spliced graph called an exon is decremented. The ME
            transcripts are already in hand here -- they arrive as the SE read
            encapsulation mask.
          - Only introns up to the configured length percentile. Long introns are
            heterogeneous enough that one median is a poor description of them, and they
            hold most intronic sequence but few of the fusions this addresses (p80 covers
            80% of introns but 22% of intronic bp).

        The estimate is the median over eligible bases INCLUDING zeros. Taking it over
        covered bases only biases it upward -- measured 3 versus 2 -- because a real
        feature inside the intron contributes to the estimate meant to describe the
        floor beneath it.

        Measured effect (2,500 introns/contig, both strands): ~33-35% of covered
        intronic bases fall below the floor, 0 protected exonic bases are touched, and
        coverage islands rise 3,450->4,436 (chr20) as smears resolve into separate
        features -- the intended outcome is more boundaries, not fewer.
        """

        exons = list()
        introns = list()
        # junction reads per intron, max over the models sharing it (None: unknown)
        junction_support = dict()
        for transcript in ME_transcripts:
            segs = sorted(transcript.get_exon_segments())
            exons.extend(segs)
            get_support = getattr(transcript, "get_intron_read_support", None)
            support = (get_support() if get_support else None) or {}
            for i in range(len(segs) - 1):
                a, b = segs[i][1] + 1, segs[i + 1][0] - 1
                if b > a:
                    introns.append((a, b))
                    J = support.get((a, b))
                    if J is not None:
                        junction_support[(a, b)] = max(J, junction_support.get((a, b), 0))

        # Distinct introns only. An intron shared by N isoforms was appended N
        # times above, so counting instances would weight the length percentile
        # -- and the docstring's "80% of introns" -- by isoform multiplicity. The
        # subtraction below already treats each coordinate pair once.
        introns = sorted(set(introns))

        if not introns:
            return

        pctile = LRAA_Globals.config.get(
            "SE_intronic_background_intron_length_pctile", 80
        )
        lengths = sorted(b - a + 1 for a, b in introns)
        idx = int((pctile / 100.0) * (len(lengths) - 1))
        max_intron_len = lengths[idx]

        # merge protected exonic intervals once
        exons.sort()
        merged_exons = list()
        for a, b in exons:
            if merged_exons and a <= merged_exons[-1][1] + 1:
                merged_exons[-1][1] = max(merged_exons[-1][1], b)
            else:
                merged_exons.append([a, b])

        cov = self._contig_base_cov
        contig_len = self._contig_seq_len
        n_introns = n_bases = n_decremented = n_guarded = 0

        # Weak-junction guard: the floor is meant to be pre-mRNA / intronic noise under a
        # well-spliced gene, i.e. well below the junction's own read support. When the
        # "intronic" median is the unspliced read-through of a single-exon gene carrying
        # a rare junction, it exceeds the junction support many-fold and subtracting it
        # erases the gene. Skip an intron whose floor exceeds
        # SE_intronic_background_max_floor_to_junction_ratio x its junction reads.
        # None disables the guard; unknown junction support never skips.
        max_floor_ratio = LRAA_Globals.config.get(
            "SE_intronic_background_max_floor_to_junction_ratio"
        )
        stats_rows = list() if LRAA_Globals.config.get("SE_weak_junction_stats_path") else None

        for a, b in introns:
            if b - a + 1 > max_intron_len:
                continue
            a = max(1, a)
            b = min(b, contig_len)
            if b <= a:
                continue

            eligible = list()
            ei = bisect.bisect_left(merged_exons, [a, -1])
            if ei > 0:
                ei -= 1
            blocked = list()
            for j in range(ei, len(merged_exons)):
                ea, eb = merged_exons[j]
                if ea > b:
                    break
                if eb >= a:
                    blocked.append((max(ea, a), min(eb, b)))
            pos = a
            for ba, bb in blocked:
                if ba > pos:
                    eligible.append((pos, ba - 1))
                pos = max(pos, bb + 1)
            if pos <= b:
                eligible.append((pos, b))
            if not eligible:
                continue

            vals = list()
            for ea, eb in eligible:
                vals.extend(cov[ea : eb + 1])
            if not vals:
                continue
            vals.sort()
            background = vals[len(vals) // 2]
            J = junction_support.get((a, b))
            guarded = (
                max_floor_ratio is not None
                and J is not None
                and J > 0
                and background > max_floor_ratio * J
            )
            if stats_rows is not None:
                stats_rows.append(("floor", contig_acc, contig_strand, a, b, b - a + 1,
                                   J, "", background, "", "", int(guarded)))
            if background <= 0:
                continue
            if guarded:
                n_guarded += 1
                continue

            n_introns += 1
            for ea, eb in eligible:
                for i in range(ea, eb + 1):
                    if cov[i] > 0:
                        n_bases += 1
                        new = cov[i] - background
                        cov[i] = new if new > 0 else 0
                        if new <= 0:
                            n_decremented += 1

        logger.info(
            "[%s%s] SE intronic background subtraction: %d introns <= %d bp treated, "
            "%d covered intronic bases adjusted, %d dropped to zero, "
            "%d introns skipped as weak junctions (floor > %s x junction reads)",
            contig_acc,
            contig_strand,
            n_introns,
            max_intron_len,
            n_bases,
            n_decremented,
            n_guarded,
            max_floor_ratio,
        )
        if stats_rows:
            from Pretty_alignment_manager import _write_weak_junction_stats

            _write_weak_junction_stats(stats_rows)

    def _initialize_contig_coverage(self):

        ## Contig Depth Array Capture
        # get genome contig sequence
        contig_seq_str = self._contig_seq_str
        contig_len = self._contig_seq_len
        try:
            logging.info(
                "[{}{}] initing coverage array of len: {}".format(
                    self._contig_acc, self._contig_strand, contig_len
                )
            )
        except Exception:
            logging.info("initing coverage array of len: {}".format(contig_len))
        if contig_len > Splice_graph._max_genomic_contig_length:
            raise RuntimeError(
                "genomic contig length {} exceeds maximum allowed {}".format(
                    contig_len, Splice_graph._max_genomic_contig_length
                )
            )

        # init depth of coverage array
        self._contig_base_cov = [0 for i in range(0, contig_len + 1)]

        logging.info(
            "[{}{}] coverage array initialized; populating from alignments next".format(
                self._contig_acc, self._contig_strand
            )
        )

        return

    def _populate_exon_coverage_and_extract_introns(
        self,
        bam_filename,
        contig_acc,
        contig_strand,
        quant_mode,
        restrict_splice_type,
        SE_read_encapsulation_mask,
    ):

        ## Intron Capture

        intron_counter = defaultdict(int)

        intron_to_read_types = defaultdict(set)

        intron_splice_site_support = defaultdict(int)

        # weighted reads per intron chain, for retain_alt_intron_requires_shared_chain
        chain_counter = (
            defaultdict(float)
            if not quant_mode
            and LRAA_Globals.config["min_reads_retain_alt_intron"] > 0
            and LRAA_Globals.config["retain_alt_intron_requires_shared_chain"]
            else None
        )

        # get read alignments
        # - illumina and pacbio reads filtered based on tech-specific min per_id
        # - pretty alignments: store the pysam alignment record along with inferred transcript exons segments.
        pretty_alignment_manager = Pretty_alignment_manager(self)
        pretty_alignments = pretty_alignment_manager.retrieve_pretty_alignments(
            contig_acc,
            contig_strand,
            self._contig_seq_str,
            bam_filename,
            region_lend=self._region_lend,
            region_rend=self._region_rend,
            use_cache=False,
            try_correct_alignments=False,
            per_id_QC_raise_error=True,
            restrict_splice_type=restrict_splice_type,
            SE_read_encapsulation_mask=SE_read_encapsulation_mask,
        )

        assert contig_strand in ("+", "-")

        try:
            logger.info(
                "[{}{}] -got {} pretty alignments.".format(
                    contig_acc, contig_strand, len(pretty_alignments)
                )
            )
        except Exception:
            logger.info("-got {} pretty alignments.".format(len(pretty_alignments)))

        total_read_alignments_used = 0

        ## do not count boundaries with soft clipping for TSS sites.  TODO:// examine polyA on reads for polyA sites.
        TSS_position_counter = defaultdict(int)
        polyA_position_counter = defaultdict(int)
        # cell-type aware site pruning (site_cell_clusters_tsv): the same read ends,
        # split by the read's cell cluster; discovery only
        site_clusters = None if quant_mode else SiteClusters.get_barcode_clusters()
        TSS_cluster_counter = SiteClusters.new_cluster_counter() if site_clusters else None
        polyA_cluster_counter = SiteClusters.new_cluster_counter() if site_clusters else None
        n_site_reads_barcoded = 0
        n_site_reads_clustered = 0
        # TSS position -> {(5' G-run length, absorbable genomic G's, read is spliced):
        # weighted reads} (TSS_cap_calibration.cap_call decides which are informative);
        # only with prune_uncapped_alt_TSS or require_cap_for_new_TSS, and only
        # in discovery: both rules decide which TSSs models may start at, and a
        # quant-only run's models are fixed, so its read assignment stays as before.
        TSS_cap_counter = (
            defaultdict(lambda: defaultdict(float))
            if not quant_mode
            and (
                LRAA_Globals.config.get("prune_uncapped_alt_TSS", False)
                or LRAA_Globals.config.get("require_cap_for_new_TSS", False)
            )
            else None
        )

        # Debug read support logs only when the corresponding feature inference is enabled
        TSS_reads_ofh = None
        POLYA_reads_ofh = None
        if LRAA_Globals.DEBUG and LRAA_Globals.config["infer_TSS"]:
            TSS_reads_ofh = open("__TSS_read_support.tsv", "at")
        if LRAA_Globals.DEBUG and LRAA_Globals.config["infer_PolyA"]:
            POLYA_reads_ofh = open("__POLYA_read_support.tsv", "at")

        if contig_strand == "+":
            pretty_alignments = sorted(
                pretty_alignments, key=lambda x: x.get_alignment_span()
            )
        else:
            pretty_alignments = sorted(
                pretty_alignments, key=lambda x: list(reversed(x.get_alignment_span()))
            )

        # progress logging setup
        try:
            log_interval = LRAA_Globals.config.get(
                "splice_graph_log_progress_interval_sec", 30.0
            )
        except Exception:
            log_interval = 30.0
        t0 = time.time()
        last_log = t0
        processed = 0
        total = len(pretty_alignments)
        total_bases_added = 0

        def _rss_mb():
            try:
                import psutil  # type: ignore

                return psutil.Process(os.getpid()).memory_info().rss / (1024.0 * 1024.0)
            except Exception:
                return None

        def _capture_site_ends(
            pretty_alignment, read_name, read_weight, count_TSS=True, count_polyA=True
        ):
            """Count the read's TSS and PolyA ends (and their cluster / cap tallies)."""
            nonlocal n_site_reads_barcoded, n_site_reads_clustered
            align_lend, align_rend = pretty_alignment.get_alignment_span()
            read_cluster = None
            if site_clusters is not None:
                read_barcode = SiteClusters.barcode_of_read_name(read_name)
                if read_barcode is not None:
                    n_site_reads_barcoded += 1
                    read_cluster = site_clusters.get(read_barcode)
                    if read_cluster is not None:
                        n_site_reads_clustered += 1

            TSS_pos, polyA_pos = (
                (align_lend, align_rend)
                if contig_strand == "+"
                else (align_rend, align_lend)
            )
            TSS_pos_soft_clipping = (
                pretty_alignment.left_soft_clipping
                if contig_strand == "+"
                else pretty_alignment.right_soft_clipping
            )
            polyA_pos_soft_clipping = (
                pretty_alignment.right_soft_clipping
                if contig_strand == "+"
                else pretty_alignment.left_soft_clipping
            )

            ######################
            ## Capture TSS support

            if (
                count_TSS
                and TSS_pos_soft_clipping <= LRAA_Globals.config["max_soft_clip_at_TSS"]
            ):
                TSS_position_counter[TSS_pos] += read_weight
                if read_cluster is not None:
                    v = TSS_cluster_counter[read_cluster][TSS_pos]
                    v[0] += read_weight
                    v[1] += 1
                if TSS_cap_counter is not None:
                    G_run = pretty_alignment.get_five_prime_G_run()
                    if G_run is not None:
                        TSS_cap_counter[TSS_pos][
                            (
                                min(G_run, 8),
                                genomic_G_run_at_start(
                                    self._contig_seq_str, TSS_pos, contig_strand == "+"
                                ),
                                pretty_alignment.has_introns(),
                            )
                        ] += read_weight
                if TSS_reads_ofh is not None:
                    print(
                        "\t".join(
                            [
                                contig_acc,
                                contig_strand,
                                str(TSS_pos),
                                read_name,
                                pretty_alignment.get_pretty_alignment_string(
                                    contig_acc
                                ),
                            ]
                        ),
                        file=TSS_reads_ofh,
                    )

            ########################
            ## Capture PolyA support

            if (
                count_polyA
                and polyA_pos_soft_clipping
                <= LRAA_Globals.config["max_soft_clip_at_PolyA"]
            ):
                polyA_position_counter[polyA_pos] += read_weight
                if read_cluster is not None:
                    v = polyA_cluster_counter[read_cluster][polyA_pos]
                    v[0] += read_weight
                    v[1] += 1
                if POLYA_reads_ofh is not None:
                    print(
                        "\t".join(
                            [
                                contig_acc,
                                contig_strand,
                                str(polyA_pos),
                                read_name,
                                f"polyA_sc:{polyA_pos_soft_clipping}",
                                pretty_alignment.get_pretty_alignment_string(
                                    contig_acc
                                ),
                            ]
                        ),
                        file=POLYA_reads_ofh,
                    )

        for pretty_alignment in pretty_alignments:

            read_name = pretty_alignment.get_read_name()
            align_lend, align_rend = pretty_alignment.get_alignment_span()

            # Reads reaching the splice graph may have been thinned by coverage
            # normalization, which accepts a read with a probability that follows
            # local depth. Counting each surviving read as one would then measure
            # the sampling rate as much as the evidence, and every support
            # comparison here is between features whose reads sat at different
            # depths. The normalizer records 1/p, so summing weights estimates
            # what an unnormalized bam would have shown. Absent the tag -- an
            # unnormalized bam, or a read written before this was recorded -- the
            # weight is 1 and counting is unchanged.
            read_weight = pretty_alignment.get_normalization_weight()

            _capture_site_ends(pretty_alignment, read_name, read_weight)

            alignment_segments = pretty_alignment.get_pretty_alignment_segments()
            # print("Pretty alignment segments: " + str(alignment_segments))
            logger.log(LRAA_Globals.TRACE, 
                "Pretty alignment for read {} : {}".format(
                    read_name, str(alignment_segments)
                )
            )

            read_type = pretty_alignment.get_read_type()

            if len(alignment_segments) > 1:
                # ensure proper consensus splice sites.
                introns_list = self._get_introns_matching_splicing_consensus(
                    alignment_segments
                )

                # print("introns list: " + str(introns_list))
                logger.log(LRAA_Globals.TRACE, 
                    "\tread {} : introns found: {}".format(read_name, str(introns_list))
                )
                if chain_counter is not None and introns_list:
                    chain_counter[
                        tuple(
                            (left[1] + 1, right[0] - 1)
                            for left, right in zip(
                                alignment_segments, alignment_segments[1:]
                            )
                        )
                    ] += read_weight

                for intron in introns_list:
                    intron_counter[intron] += read_weight
                    intron_to_read_types[intron].add(read_type)

                    intron_lend, intron_rend, splice_orient = intron
                    intron_splice_site_support[intron_lend] += read_weight
                    intron_splice_site_support[intron_rend] += read_weight

            total_read_alignments_used += 1
            processed += 1
            # add to coverage
            for segment in alignment_segments:
                for i in range(segment[0], segment[1] + 1):
                    if i > self._contig_seq_len:
                        break

                    self._contig_base_cov[i] += read_weight
                try:
                    total_bases_added += segment[1] - segment[0] + 1
                except Exception:
                    pass

            # periodic progress log
            if log_interval and log_interval > 0:
                now = time.time()
                if now - last_log >= float(log_interval):
                    frac = processed / max(total, 1)
                    rate = processed / max(now - t0, 1e-6)
                    rss = _rss_mb()
                    mem_txt = f" rss={rss:.1f}MB" if rss is not None else ""
                    logger.info(
                        f"[{contig_acc}{contig_strand}] [sg-populate] {processed}/{total} ({frac*100:.2f}%) bases+=~{total_bases_added} intron_candidates={len(intron_counter)} rate={rate:.2f}/s{mem_txt}"
                    )
                    last_log = now

        # combined_graph_reuse_ME_graph: the ME graph's TSS and PolyA sites also count the
        # ends of unspliced reads that lie within the exons spliced reads cover (they are
        # fragments of the spliced isoforms: many real ends are reached almost only by
        # them). They add ends only: no coverage, no introns. Reads crossing uncovered
        # (intronic) sequence are left to the SE pass.
        # With ME_graph_unspliced_ends_require_spliced_end, an unspliced read's end counts
        # only where at least one spliced read also ends within half the site window: the
        # unspliced reads add support to a spliced-read end, but cannot create a site
        # alone (unspliced-only ends were often A-rich internal priming, 2026-12-25).
        # ME_graph_sites_count_unspliced_TSS = False keeps their 5' ends out entirely
        # (5' ends of unspliced reads in 3' data are mostly truncations).
        if (
            restrict_splice_type == "ME"
            and not quant_mode
            and LRAA_Globals.config.get("combined_graph_reuse_ME_graph", False)
            and LRAA_Globals.config.get("ME_graph_sites_count_compatible_unspliced_reads", True)
        ):
            overhang = max(
                LRAA_Globals.config["max_dist_between_alt_TSS_sites"],
                LRAA_Globals.config["max_dist_between_alt_polyA_sites"],
            ) // 2
            # runs of bases with spliced-read coverage: run_starts[k]..run_ends[k]
            import numpy as np

            covered = np.asarray(self._contig_base_cov) > 0
            edges = np.diff(np.concatenate(([0], covered.view(np.int8), [0])))
            run_starts = np.flatnonzero(edges == 1).tolist()
            run_ends = (np.flatnonzero(edges == -1) - 1).tolist()
            del covered, edges
            require_spliced = LRAA_Globals.config.get(
                "ME_graph_unspliced_ends_require_spliced_end", True
            )
            # "in_introns": the spliced-end requirement applies only to ends inside an
            # intron; intronic unspliced ends were most of the extra, atlas-poor PolyA
            # sites (2026-12-26).
            intron_spans = None
            if require_spliced == "in_introns":
                intron_spans = list(getattr(self, "_guide_intronic_spans", []) or [])
                if (
                    LRAA_Globals.config.get(
                        "ME_graph_unspliced_ends_intron_source", "annotated"
                    )
                    == "annotated_and_reads"
                ):
                    intron_spans.extend(
                        (il, ir)
                        for (il, ir, _o), c in intron_counter.items()
                        if c >= Splice_graph._min_intron_support
                    )
                intron_spans = Splice_graph._merge_spans(intron_spans)
            intron_span_starts = [a for a, _b in intron_spans] if intron_spans else []

            def _in_intron(pos):
                i = bisect.bisect_right(intron_span_starts, pos) - 1
                return i >= 0 and pos <= intron_spans[i][1]

            def _need_spliced(pos):
                if intron_spans is None:
                    return bool(require_spliced)
                return _in_intron(pos)
            TSS_mode = LRAA_Globals.config.get("ME_graph_sites_count_unspliced_TSS", True)
            support_only_TSS = TSS_mode == "support_only"
            use_TSS = bool(TSS_mode)
            # support_only: the spliced reads' TSS tallies, restored before site calling;
            # the unspliced reads' share is kept aside and added to the sites afterwards
            spliced_only_TSS_counter = (
                dict(TSS_position_counter) if support_only_TSS else None
            )
            # spliced-read ends recorded so far (the main loop saw spliced reads only)
            spliced_TSS = sorted(p for p, w in TSS_position_counter.items() if w > 0)
            spliced_polyA = sorted(p for p, w in polyA_position_counter.items() if w > 0)
            TSS_d = LRAA_Globals.config["max_dist_between_alt_TSS_sites"] // 2
            polyA_d = LRAA_Globals.config["max_dist_between_alt_polyA_sites"] // 2

            def _has_spliced_end(sorted_pos, pos, d):
                i = bisect.bisect_left(sorted_pos, pos - d)
                return i < len(sorted_pos) and sorted_pos[i] <= pos + d

            n_TSS_counted = n_polyA_counted = 0
            n_unspliced = n_unspliced_used = 0
            unspliced_alignments = pretty_alignment_manager.retrieve_pretty_alignments(
                contig_acc,
                contig_strand,
                self._contig_seq_str,
                bam_filename,
                region_lend=self._region_lend,
                region_rend=self._region_rend,
                use_cache=False,
                try_correct_alignments=False,
                per_id_QC_raise_error=True,
                restrict_splice_type="SE",
                SE_read_encapsulation_mask=None,
            )
            for pretty_alignment in unspliced_alignments:
                n_unspliced += 1
                lend, rend = pretty_alignment.get_alignment_span()
                lo, hi = lend + overhang, min(rend - overhang, self._contig_seq_len)
                if lo > hi:
                    lo = hi = (lend + rend) // 2
                k = bisect.bisect_right(run_starts, lo) - 1
                if k < 0 or hi > run_ends[k]:
                    continue
                n_unspliced_used += 1
                TSS_pos, polyA_pos = (lend, rend) if contig_strand == "+" else (rend, lend)
                count_TSS = use_TSS and (
                    support_only_TSS  # cannot make a site, so no spliced-end test
                    or not _need_spliced(TSS_pos)
                    or _has_spliced_end(spliced_TSS, TSS_pos, TSS_d)
                )
                count_polyA = not _need_spliced(polyA_pos) or _has_spliced_end(
                    spliced_polyA, polyA_pos, polyA_d
                )
                if not (count_TSS or count_polyA):
                    continue
                n_TSS_counted += count_TSS
                n_polyA_counted += count_polyA
                _capture_site_ends(
                    pretty_alignment,
                    pretty_alignment.get_read_name(),
                    pretty_alignment.get_normalization_weight(),
                    count_TSS=count_TSS,
                    count_polyA=count_polyA,
                )
            logger.info(
                "[%s%s] ME graph sites: %d of %d unspliced reads lie within spliced-read "
                "exon coverage; %d TSS and %d PolyA ends counted (require spliced end: %s)",
                contig_acc, contig_strand, n_unspliced_used, n_unspliced,
                n_TSS_counted, n_polyA_counted,
                require_spliced if intron_spans is None
                else "in_introns (%d spans)" % len(intron_spans),
            )
            if support_only_TSS:
                unspliced_TSS_counter = defaultdict(float)
                for pos, w in TSS_position_counter.items():
                    extra = w - spliced_only_TSS_counter.get(pos, 0)
                    if extra > 0:
                        unspliced_TSS_counter[pos] = extra
                TSS_position_counter.clear()
                TSS_position_counter.update(spliced_only_TSS_counter)
                self._ME_unspliced_TSS_support = unspliced_TSS_counter

        try:
            logger.info(
                "[{}{}] -total read alignments used: {} (~bases added: {})".format(
                    contig_acc,
                    contig_strand,
                    total_read_alignments_used,
                    total_bases_added,
                )
            )
        except Exception:
            logger.info(
                "-total read alignments used: {} (~bases added: {})".format(
                    total_read_alignments_used, total_bases_added
                )
            )

        if chain_counter:
            for chain, count in chain_counter.items():
                for intron_coords in chain:
                    if count > self._intron_best_chain_support.get(intron_coords, 0):
                        self._intron_best_chain_support[intron_coords] = count

        # retain only those introns that meet the min threshold
        for intron_coords, count in intron_counter.items():

            read_types = intron_to_read_types[intron_coords]

            if count >= Splice_graph._min_intron_support:
                ## check splice support
                intron_lend, intron_rend, intron_orient = intron_coords
                splice_support_left = intron_splice_site_support[intron_lend]
                splice_support_right = intron_splice_site_support[intron_rend]

                min_support = min(splice_support_left, splice_support_right)
                max_support = max(splice_support_left, splice_support_right)

                frac_intron_support = min_support / max_support
                intron_coords_key = "{}:{}".format(intron_lend, intron_rend)
                # if frac_intron_support >= Splice_graph._min_alt_splice_freq:
                intron_obj = Intron(
                    self._contig_acc, intron_lend, intron_rend, intron_orient, count
                )
                intron_obj.add_read_types(list(read_types))

                logger.log(LRAA_Globals.TRACE, 
                    "Adding intron {} with frac_intron_support {}".format(
                        intron_coords_key, frac_intron_support
                    )
                )
                self._intron_objs[intron_coords_key] = intron_obj
                # else:
                #    logger.debug("Excluding intron {} with insufficient frac_intron_support {} (below threshold Splice_graph._min_alt_splice_freq {})".format(intron_coords_key, frac_intron_support, Splice_graph._min_alt_splice_freq))

        # A read whose junctions were all declined has no path through this graph, so its
        # locus cannot be reconstructed from reads alone. Annotation-supplied junctions do
        # not pass through this check, so such a locus is still reachable when the model is
        # provided. Report the two reasons separately: a wrong-strand motif means the
        # sequence supports the junction in the opposite orientation, while no motif means
        # it is canonical in neither.
        if self._junctions_rejected_wrong_strand or self._junctions_rejected_no_motif:
            logger.info(
                "[%s%s] %d read junction(s) declined by the splice-motif check: %d with a motif implying the opposite strand, %d with no canonical motif in either orientation. Loci reachable only through these junctions cannot be reconstructed from reads.",
                contig_acc,
                contig_strand,
                len(self._junctions_rejected_wrong_strand)
                + len(self._junctions_rejected_no_motif),
                len(self._junctions_rejected_wrong_strand),
                len(self._junctions_rejected_no_motif),
            )

        # Define TSS and PolyA sites
        #    unless it's derived from the input annotation in quant-only mode, in which case we'll limit ourselves to that.
        if getattr(self, "_fixed_sites", None) is not None:
            self._incorporate_fixed_sites(
                contig_acc, contig_strand, TSS_position_counter, polyA_position_counter
            )

        elif not (quant_mode and (len(self._TSS_objs) > 0 or len(self._PolyA_objs) > 0)):

            if site_clusters is not None:
                SiteClusters.check_match_rate(
                    n_site_reads_barcoded,
                    n_site_reads_clustered,
                    f"{contig_acc}{contig_strand}",
                )
                logger.info(
                    "[%s%s] cell-type aware site pruning: %d of %d barcoded reads in a cluster",
                    contig_acc,
                    contig_strand,
                    n_site_reads_clustered,
                    n_site_reads_barcoded,
                )

            if LRAA_Globals.config["infer_TSS"]:
                n_before = len(self._TSS_objs)
                self._incorporate_TSS_objects(
                    contig_acc,
                    contig_strand,
                    TSS_position_counter,
                    TSS_cap_counter=TSS_cap_counter,
                    cluster_counter=TSS_cluster_counter,
                )
                unspliced_support = getattr(self, "_ME_unspliced_TSS_support", None)
                if unspliced_support:
                    self._add_unspliced_TSS_support(
                        contig_acc, contig_strand, self._TSS_objs[n_before:],
                        unspliced_support,
                    )
                self._ME_unspliced_TSS_support = None

            if LRAA_Globals.config["infer_PolyA"]:
                self._incorporate_PolyA_objects(
                    contig_acc,
                    contig_strand,
                    polyA_position_counter,
                    cluster_counter=polyA_cluster_counter,
                )

        return

    def _add_unspliced_TSS_support(self, contig_acc, contig_strand, TSS_objs, unspliced_support):
        """ME_graph_sites_count_unspliced_TSS = "support_only": unspliced reads' 5' ends
        within half the TSS site window of a TSS called from spliced reads add to its
        read support (each end to its nearest site); ends near no site count nowhere."""
        D = LRAA_Globals.config["max_dist_between_alt_TSS_sites"] // 2
        sites = sorted(TSS_objs, key=lambda o: o.get_coords()[0])
        pos = [o.get_coords()[0] for o in sites]
        added = defaultdict(float)
        n_used = n_unused = 0.0
        for p, w in unspliced_support.items():
            i = bisect.bisect_left(pos, p)
            best = None
            for j in (i - 1, i):
                if 0 <= j < len(pos) and abs(pos[j] - p) <= D:
                    if best is None or abs(pos[j] - p) < abs(pos[best] - p):
                        best = j
            if best is None:
                n_unused += w
                continue
            added[best] += w
            n_used += w
        for j, w in added.items():
            sites[j].set_read_support(sites[j].get_read_support() + w)
        logger.info(
            "[%s%s] ME graph TSS (support_only): unspliced 5' ends add %.1f reads to %d of "
            "%d spliced-read TSS sites; %.1f near no site not counted",
            contig_acc, contig_strand, n_used, len(added), len(sites), n_unused,
        )

    @staticmethod
    def _site_within_window(site_objs, position, window):
        """An existing site of this type within `window` of `position`, or None.

        TSS and PolyA sites had no interning of any kind, unlike introns
        (_intron_objs / get_intron_node_obj), so the annotation pass appended a second
        object wherever the read pass had already put one. Two nodes of one type at one
        coordinate render identically under canonical_simple_path -- which keys on node
        TYPE and coordinates precisely so the key survives id drift between runs -- and
        StreamingQuant.AssignmentTable refuses the pair rather than merge row sets whose
        weights and mp ids differ.

        A window rather than an exact coordinate, because peak selection names ONE
        position out of a cluster: the read pass and the annotation pass cluster
        different evidence and can land a few bases apart on one biological site. Where
        the reads have already called a site in the neighbourhood they are the better
        evidence for where the boundary is, so the annotation defers to them.
        """
        for obj in site_objs:
            lend, _rend = obj.get_coords()
            if abs(lend - position) <= window:
                return obj
        return None

    def _incorporate_fixed_sites(
        self, contig_acc, contig_strand, TSS_position_counter, polyA_position_counter
    ):
        """combined_graph_fixed_sites: make this graph's TSS/PolyA sites copies of the
        given ones (self._fixed_sites), at the same positions, with read support
        recounted from this build's read ends: each read-end position goes to the
        nearest given site within the alt-site window. A site keeps at least the support
        it had in its own graph. Verdicts made there travel with it: cap counts, the
        clusters that kept it, PAS-provisional status."""
        kinds = (
            ("TSS", TSS, TSS_position_counter, "max_dist_between_alt_TSS_sites",
             self._TSS_objs, LRAA_Globals.config["infer_TSS"]),
            ("POLYA", PolyAsite, polyA_position_counter,
             "max_dist_between_alt_polyA_sites", self._PolyA_objs,
             LRAA_Globals.config["infer_PolyA"]),
        )
        for kind, cls, counter, window_key, objs, enabled in kinds:
            if not enabled:
                continue
            given = [
                s for s in (self._fixed_sites.get(kind) or [])
                if s.get_orient() == contig_strand
            ]
            if not given:
                continue
            window = LRAA_Globals.config[window_key]
            given = sorted(given, key=lambda s: s.get_coords()[0])
            given_pos = [s.get_coords()[0] for s in given]
            support = [0.0] * len(given)
            for pos, n in counter.items():
                i = bisect.bisect_left(given_pos, pos)
                best = None
                for j in (i - 1, i):
                    if 0 <= j < len(given_pos):
                        d = abs(given_pos[j] - pos)
                        if d <= window and (best is None or d < best[0]):
                            best = (d, j)
                if best is not None:
                    support[best[1]] += n
            have = {o.get_coords()[0] for o in objs}
            n_new = 0
            for src, n in zip(given, support):
                pos = src.get_coords()[0]
                if pos in have:
                    continue  # a second bam of the same build
                obj = cls(contig_acc, pos, pos, contig_strand,
                          max(n, src.get_read_support()))
                if kind == "TSS":
                    obj.set_cap_counts(getattr(src, "_cap_informative", 0),
                                       getattr(src, "_cap_marked", 0))
                elif src.is_pas_provisional():
                    obj.set_pas_provisional()
                if getattr(src, "cluster_kept", None):
                    obj.cluster_kept = src.cluster_kept
                objs.append(obj)
                have.add(pos)
                n_new += 1
            logger.info(
                "[{}{}] combined graph fixed sites: {} {} sites taken as given".format(
                    contig_acc, contig_strand, n_new, kind
                )
            )
        if LRAA_Globals.DEBUG:
            append_log_file("__prefilter_TSS_info.bed", self._TSS_objs)
            append_log_file("__prefilter_PolyAsite_info.bed", self._PolyA_objs)

    # ---------------------------------------------------------------------------------
    # combined_graph_reuse_ME_graph: the ME graph, kept, with the SE models layered in
    # ---------------------------------------------------------------------------------

    def site_snapshot(self):
        """(kind, position, read support, id) of every TSS/PolyA node in the graph."""
        out = set()
        for node in self._splice_graph or []:
            if type(node) in (TSS, PolyAsite):
                out.add(
                    (type(node).__name__, node.get_coords()[0], node.get_read_support(),
                     node.get_id())
                )
        return out

    def _endorse_SE_polyA_sites_for_spliced(self, transcripts):
        """combined_graph_reuse_ME_graph: an SE-only PolyA site is endorsed for spliced
        paths (moved from _SE_only_site_ids to _SE_site_endorsed_ids) when

        - a spliced model's 3' end lies within max_dist_between_alt_polyA_sites / 2 of
          the site, and
        - an unspliced (non-reference) model whose 3' end lies within that distance of
          the site sits inside that spliced model's terminal exon (extended to the
          site): the unspliced reads ending there are 3' fragments of the spliced model.

        Returns the number of sites endorsed."""
        strand = self._contig_strand
        half = LRAA_Globals.config["max_dist_between_alt_polyA_sites"] // 2
        plus = strand == "+"

        def end3(t):
            lend, rend = t.get_coords()
            return rend if plus else lend

        spliced, unspliced = [], []
        for t in transcripts:
            if t.get_strand() != strand:
                continue
            if t.has_introns():
                segs = sorted(t.get_exon_segments())
                spliced.append((end3(t), segs[-1] if plus else segs[0]))
            elif not t.is_reference_annotation_model():
                unspliced.append((end3(t),) + tuple(t.get_coords()))

        n = 0
        for obj in self._PolyA_objs:
            oid = obj.get_id()
            if oid not in self._SE_only_site_ids:
                continue
            pos = obj.get_coords()[0]
            frags = [u for u in unspliced if abs(u[0] - pos) <= half]
            if not frags:
                continue
            ok = False
            for e, (tl, tr) in spliced:
                if abs(e - pos) > half:
                    continue
                lo = tl if plus else min(tl, pos) - half
                hi = max(tr, pos) + half if plus else tr
                if any(lo <= ul and ur <= hi for _, ul, ur in frags):
                    ok = True
                    break
            if ok:
                self._SE_only_site_ids.discard(oid)
                self._SE_site_endorsed_ids.add(oid)
                n += 1
        return n

    def layer_in_models(self, transcripts, added_sites=None, fill_spans=None):
        """combined_graph_reuse_ME_graph: layer models (SE models, reference
        transcripts) into this finished graph in place, as the combined-graph build
        folds input transcripts in, without re-reading reads and without touching the
        sites already here or their verdicts.

        - the graph is fractured at every model's outer ends (as
          fracture_splice_graph_at_input_transcript_bounds does at segmentation);
        - a single-exon model's span is covered by exon nodes: the parts no node covers
          get new exon nodes, joined to the nodes they abut (a span crossing an intron
          becomes a retained-intron route); spliced models are not filled -- the ME
          graph already took the spliced references in, and pruned what it pruned;
        - added_sites ({"TSS": [...], "POLYA": [...]}, the SE pass's sites the ME graph
          has no site near) become new site nodes, copies keeping their read support
          and verdict fields, tagged SE-only: a spliced path never ends on one.

        fill_spans: optional (lend, rend) regions (the SE graph's exon segments) whose
        parts no node covers get exon nodes, joined to the nodes they abut, without
        fracturing existing nodes: so unspliced reads there have a path.

        Then the node index, interval tree and components are rebuilt. No pruning,
        merging or site filtering runs. Returns a dict of counts."""
        sg = self._splice_graph
        strand = self._contig_strand
        stats = defaultdict(int)

        exon_tree = itree.IntervalTree(
            itree.Interval(n._lend, n._rend + 1, n) for n in sg if type(n) == Exon
        )
        contig_len = self._contig_seq_len

        def exons_at(pos):
            return [iv.data for iv in exon_tree[pos]]

        def split_at(pos):
            """Make pos the first base of an exon node (boundary between pos-1, pos)."""
            for e in exons_at(pos):
                lend, rend = e.get_coords()
                if lend < pos <= rend:
                    preds = list(sg.predecessors(e))
                    succs = list(sg.successors(e))
                    left = Exon(self._contig_acc, lend, pos - 1, strand,
                                self._get_mean_coverage(lend, pos - 1))
                    right = Exon(self._contig_acc, pos, rend, strand,
                                 self._get_mean_coverage(pos, rend))
                    sg.remove_node(e)
                    exon_tree.remove(itree.Interval(lend, rend + 1, e))
                    sg.add_node(left)
                    sg.add_node(right)
                    for p in preds:
                        sg.add_edge(p, left)
                    for s in succs:
                        sg.add_edge(right, s)
                    sg.add_edge(left, right)
                    exon_tree[lend : pos] = left
                    exon_tree[pos : rend + 1] = right
                    stats["exon_splits"] += 1
                    return

        introns_by_lend = defaultdict(list)
        introns_by_rend = defaultdict(list)
        for n in sg:
            if type(n) == Intron:
                introns_by_lend[n._lend].append(n)
                introns_by_rend[n._rend].append(n)

        def fill(L, R, fracture=True):
            if fracture:
                split_at(L)
                split_at(R + 1)
            covering = sorted(
                {iv.data for iv in exon_tree[L : R + 1]}, key=lambda e: e._lend
            )
            gaps = []
            cursor = L
            for e in covering:
                if e._lend > cursor:
                    gaps.append((cursor, e._lend - 1))
                cursor = max(cursor, e._rend + 1)
            if cursor <= R:
                gaps.append((cursor, R))
            for gl, gr in gaps:
                g = Exon(self._contig_acc, gl, gr, strand, self._get_mean_coverage(gl, gr))
                sg.add_node(g)
                exon_tree[gl : gr + 1] = g
                stats["exons_added"] += 1
                for intron in introns_by_rend.get(gl - 1, []):
                    sg.add_edge(intron, g)
                for intron in introns_by_lend.get(gr + 1, []):
                    sg.add_edge(g, intron)
            # consecutive exon nodes within the span are joined
            span = sorted({iv.data for iv in exon_tree[L - 1 : R + 2]}, key=lambda e: e._lend)
            for a, b in zip(span, span[1:]):
                if a._rend + 1 == b._lend and not sg.has_edge(a, b):
                    sg.add_edge(a, b)
                    stats["exon_edges_added"] += 1

        for t in transcripts or []:
            if strand is not None and t.get_orient() != strand:
                continue
            lend, rend = t.get_coords()
            lend = max(1, lend)
            rend = min(rend, contig_len) if contig_len else rend
            if t.has_introns():
                split_at(lend)
                split_at(rend + 1)
            else:
                fill(lend, rend)
                stats["monoexonic_layered"] += 1

        for lo, hi in fill_spans or []:
            n_before = stats["exons_added"]
            fill(max(1, lo), min(hi, contig_len) if contig_len else hi, fracture=False)
            stats["fill_span_exons_added"] += stats["exons_added"] - n_before

        def attach_site(obj, kind, pos):
            """Attach a site node to the exon it ends (splitting one if needed);
            False when no exon node covers the position."""
            at_lend = (kind == "TSS") == (strand == "+")
            split_at(pos if at_lend else pos + 1)
            exon = None
            for e in exons_at(pos):
                if (e._lend == pos) if at_lend else (e._rend == pos):
                    exon = e
            if exon is None:
                return False
            sg.add_node(obj)
            if at_lend:
                sg.add_edge(obj, exon)
            else:
                sg.add_edge(exon, obj)
            return True

        # ME sites that sat on no exon in the ME graph (added there as isolated nodes)
        # are attached where a layered model now gives them one: the site and its
        # verdict are the ME graph's; only its exon is new.
        for node in list(sg):
            if type(node) in (TSS, PolyAsite) and sg.degree(node) == 0:
                kind = "TSS" if type(node) == TSS else "POLYA"
                if attach_site(node, kind, node.get_coords()[0]):
                    stats[f"{kind}_ME_isolated_site_attached"] += 1

        # SE-only sites
        kinds = (
            ("TSS", TSS, self._TSS_objs, LRAA_Globals.config["infer_TSS"]),
            ("POLYA", PolyAsite, self._PolyA_objs, LRAA_Globals.config["infer_PolyA"]),
        )
        for kind, cls, objs, enabled in kinds:
            if not enabled:
                continue
            have = {o.get_coords()[0] for o in objs}
            for src in (added_sites or {}).get(kind) or []:
                if src.get_orient() != strand:
                    continue
                pos = src.get_coords()[0]
                if pos in have:
                    continue
                obj = cls(self._contig_acc, pos, pos, strand, src.get_read_support())
                if kind == "TSS":
                    obj.set_cap_counts(getattr(src, "_cap_informative", 0),
                                       getattr(src, "_cap_marked", 0))
                elif src.is_pas_provisional():
                    obj.set_pas_provisional()
                if getattr(src, "cluster_kept", None):
                    obj.cluster_kept = src.cluster_kept
                obj.site_origin = "SE"
                if not attach_site(obj, kind, pos):
                    stats[f"{kind}_SE_site_no_exon"] += 1
                    logger.warning(
                        "[%s%s] SE %s site at %d has no exon in the reused ME graph; skipped",
                        self._contig_acc, strand, kind, pos,
                    )
                    continue
                objs.append(obj)
                have.add(pos)
                self._SE_only_site_ids.add(obj.get_id())
                stats[f"{kind}_SE_sites_added"] += 1

        # SE-only PolyA sites that are a spliced model's 3' end: the unspliced reads
        # ending there are 3' fragments of that model, so the spliced model may end on
        # the site too (the site is still the SE pass's, with its read support and
        # verdict; no new spliced structure or end is made).
        if LRAA_Globals.config.get("combined_graph_SE_polyA_endorse_spliced", True):
            n = self._endorse_SE_polyA_sites_for_spliced(transcripts)
            if n:
                stats["POLYA_SE_sites_endorsed_for_spliced"] += n

        # the graph now stands for all reads
        self._reused_ME_graph = True
        self._restrict_splice_type = None
        self._SE_read_encapsulation_mask = None

        self._finalize_splice_graph()
        self._components = self._discover_connected_components_with_progress(
            self._contig_acc, strand, stage_label="reuse_ME_graph"
        )
        self._assign_nodes_to_components_with_progress(self._contig_acc, strand)

        if LRAA_Globals.DEBUG:
            with open("__reused_ME_graph.nodes.tsv", "at") as ofh:
                for node in sorted(sg, key=lambda n: (n._lend, n._rend)):
                    ofh.write("\t".join([
                        self._contig_acc, strand, node.get_id(), type(node).__name__,
                        str(node._lend), str(node._rend),
                        ",".join(p.get_id() for p in sg.predecessors(node)),
                        ",".join(q.get_id() for q in sg.successors(node)),
                        "SE_only" if node.get_id() in self._SE_only_site_ids
                        else ("SE_endorsed" if node.get_id() in self._SE_site_endorsed_ids else ""),
                    ]) + "\n")

        logger.info(
            "[%s%s] reuse ME graph: layered models in: %s",
            self._contig_acc, strand,
            ", ".join(f"{k}={v}" for k, v in sorted(stats.items())) or "no change",
        )
        return dict(stats)

    # (contig, strand) -> (baseline, active), per process; see
    # _calibrate_TSS_cap_signature
    _TSS_cap_calibration = dict()

    def _calibrate_TSS_cap_signature(self, TSS_cap_counter, peak_positions, window):
        """Baseline G count and whether this library shows the cap signature.

        Baseline: the most common 5' G run among informative read starts farther than
        `window` from every TSS peak (mostly truncated and body starts). Capped: one G
        more than that. Enabled when peak starts are capped more often than non-peak
        starts by min_TSS_cap_signal_delta. Returns (baseline, active, stats).

        Spliced reads only. Unspliced reads -- most of a nucleus library -- pile up at
        5' truncation points that count as peaks, which dilutes the contrast (FTD
        chr19, all reads: 13% capped at peaks vs 5% elsewhere; spliced: 40% vs 11%).
        A build with too few spliced reads (the SE graph) reuses the last calibration
        of the same contig strand in this process.

        The contrast is taken per peak: the upper quartile of the peaks' capped
        fractions (peaks with min_TSS_cap_calibration_peak_reads or more) against the
        non-peak rate. Pooling the reads of all peaks let one deep uncapped pile-up
        switch off a whole strand (FTD chr10:10-20 Mb plus strand, VIM's 5'
        truncation site: 13% vs 6% pooled). With fewer than
        min_TSS_cap_calibration_peaks such peaks the pooled reads decide.

        TSS_cap_signature "on" skips the contrast (for a run whose reads are too few
        to calibrate, e.g. part of a library whose whole run showed the signature); the baseline then needs only min_TSS_cap_baseline_reads.
        "off" disables the cap rules.
        """
        cfg = LRAA_Globals.config
        mode = cfg.get("TSS_cap_signature", "auto")
        if mode == "off":
            return None, False, dict(TSS_cap_signature="off")
        peaks = sorted(peak_positions)

        def near_peak(pos):
            k = bisect.bisect_left(peaks, pos - window)
            return k < len(peaks) and peaks[k] <= pos + window

        at_peak = defaultdict(float)  # (run, absorb) -> weighted spliced starts
        off_peak = defaultdict(float)
        for pos, runs in TSS_cap_counter.items():
            dest = at_peak if near_peak(pos) else off_peak
            for key, w in runs.items():
                run, absorb, spliced = _cap_counter_key(key)
                if spliced:
                    dest[(run, absorb)] += w

        # starts with no absorbable G show their whole run: they set the baseline and
        # the read floors
        clear_off = defaultdict(float)
        for (run, absorb), w in off_peak.items():
            if absorb == 0:
                clear_off[run] += w
        n_off = sum(clear_off.values())
        n_at = sum(w for (run, absorb), w in at_peak.items() if absorb == 0)

        cache_key = (self._contig_acc, self._contig_strand)
        fixed_baseline = cfg.get("TSS_cap_G_baseline", "auto")
        if mode == "on" and fixed_baseline not in ("auto", None):
            # decided for the library (TSS_cap_calibration): nothing to estimate
            return int(fixed_baseline), True, dict(TSS_cap_signature="on", library_baseline=int(fixed_baseline))
        min_reads = (
            cfg["min_TSS_cap_baseline_reads"]
            if mode == "on"
            else cfg["min_TSS_cap_calibration_reads"]
        )
        if n_off < min_reads:
            if cache_key in Splice_graph._TSS_cap_calibration:
                baseline, active = Splice_graph._TSS_cap_calibration[cache_key]
                return baseline, active, dict(reused="earlier build", n_off_peak=n_off)

        baseline = cfg.get("TSS_cap_G_baseline", "auto")
        if baseline == "auto" or baseline is None:
            if n_off <= 0:
                return None, False, dict(n_peak=n_at, n_off_peak=n_off)
            baseline = max(clear_off.items(), key=lambda x: (x[1], -x[0]))[0]
        baseline = int(baseline)

        def capped_frac(d):
            n = marked = 0.0
            for (run, absorb), w in d.items():
                c = cap_call(run, absorb, baseline)
                if c is not None:
                    n += w
                    marked += w if c else 0.0
            return marked / n if n > 0 else 0.0

        frac_at = capped_frac(at_peak)
        frac_off = capped_frac(off_peak)

        # per-peak capped fractions
        positions = sorted(TSS_cap_counter.keys())
        peak_fracs = []
        for site in peaks:
            lo = bisect.bisect_left(positions, site - window)
            hi = bisect.bisect_right(positions, site + window)
            n = marked = 0.0
            for pos in positions[lo:hi]:
                for key, w in TSS_cap_counter[pos].items():
                    run, absorb, spliced = _cap_counter_key(key)
                    c = cap_call(run, absorb, baseline) if spliced else None
                    if c is not None:
                        n += w
                        if c:
                            marked += w
            if n >= cfg["min_TSS_cap_calibration_peak_reads"]:
                peak_fracs.append(marked / n)
        if len(peak_fracs) >= cfg["min_TSS_cap_calibration_peaks"]:
            peak_fracs.sort()
            contrast_at = peak_fracs[int(0.75 * (len(peak_fracs) - 1))]
        else:
            contrast_at = frac_at

        if mode == "on":
            active = n_off >= min_reads
        else:
            active = (
                n_off >= min_reads
                and n_at > 0
                and contrast_at - frac_off >= cfg["min_TSS_cap_signal_delta"]
            )
        stats = dict(
            n_peak=round(n_at, 1),
            n_off_peak=round(n_off, 1),
            capped_peak=round(frac_at, 3),
            capped_off_peak=round(frac_off, 3),
            peaks_judged=len(peak_fracs),
            capped_peak_q75=round(contrast_at, 3),
        )
        if mode == "on":
            stats["TSS_cap_signature"] = "on"
        if n_off >= min_reads:
            Splice_graph._TSS_cap_calibration[cache_key] = (baseline, active)
        return baseline, active, stats

    def _incorporate_TSS_objects(
        self,
        contig_acc,
        contig_strand,
        TSS_position_counter,
        from_reads=True,
        TSS_cap_counter=None,
        cluster_counter=None,
    ):

        if LRAA_Globals.DEBUG:
            write_pos_counter_info(
                "__prelim_TSS_raw_counts.tsv",
                TSS_position_counter,
                contig_acc,
                contig_strand,
            )

        window = LRAA_Globals.config["max_dist_between_alt_TSS_sites"]

        TSS_grouped_positions = aggregate_sites_within_window(
            TSS_position_counter,
            window,
            LRAA_Globals.config["min_alignments_define_TSS_site"],
            return_members=True,
        )

        # Read pass only, in EVERY mode -- merge included, which has no read pass at all.
        #
        # The test asks whether a position carries at least
        # TSS_window_read_enrich_factor times the median of its non-zero neighbours
        # within TSS_window_read_enrich_len: it separates a sharp pileup of read 5' ends
        # from the smear a degraded or randomly fragmented molecule leaves behind. An
        # annotation-derived counter is not a pileup -- its entries are one assertion per
        # annotated 5' end -- so peakiness is not a property it HAS, and the test
        # discards prior knowledge on a criterion that does not describe it. PolyA's own
        # read-shape gate, the internal-priming veto below, was already read-pass-only
        # for exactly this reason; this brings TSS into line with it.
        if from_reads:
            TSS_grouped_positions = filter_non_peaky_positions(
                TSS_grouped_positions, TSS_position_counter, contig_acc, contig_strand
            )

        new_read_TSS_objs = list()
        for TSS_peak in TSS_grouped_positions:
            position, count, members = TSS_peak

            if (
                Splice_graph._site_within_window(self._TSS_objs, position, window)
                is not None
            ):
                # Already called here. The reads define the boundary where they have
                # evidence; the annotation is carried only where they have none.
                continue

            if from_reads or LRAA_Globals.LRAA_MODE == "MERGE":
                site_count = count
            else:
                # Prior knowledge with no read evidence behind it in THIS library. Seeded
                # at the configured minimum: enough to be admitted and not discarded out
                # of hand, and no more, since claiming support it does not have would let
                # it outrank sites the reads actually measured.
                site_count = LRAA_Globals.config["min_alignments_define_TSS_site"]

            TSS_obj = TSS(contig_acc, position, position, contig_strand, site_count)
            if from_reads and cluster_counter:
                SiteClusters.set_site_cluster_support(TSS_obj, members, cluster_counter)
            self._TSS_objs.append(TSS_obj)
            new_read_TSS_objs.append(TSS_obj)

        if from_reads and TSS_cap_counter is not None:
            self._assign_TSS_cap_counts(
                contig_acc, contig_strand, TSS_cap_counter, new_read_TSS_objs, window
            )

        if LRAA_Globals.DEBUG:
            append_log_file("__prefilter_TSS_info.bed", self._TSS_objs)

        return

    def _assign_TSS_cap_counts(
        self, contig_acc, contig_strand, TSS_cap_counter, TSS_objs, window
    ):
        """Calibrate the cap signature and give each read-defined TSS its cap counts.

        A site's reads are those starting within `window` of it, as for its read count.
        """
        baseline, active, stats = self._calibrate_TSS_cap_signature(
            TSS_cap_counter, [t.get_coords()[0] for t in TSS_objs], window
        )
        self._TSS_cap_active = active
        self._TSS_cap_baseline = baseline
        logger.info(
            "[{}{}] TSS cap signature: baseline G run {}, {} ({})".format(
                contig_acc,
                contig_strand,
                baseline,
                "active" if active else "inactive",
                ", ".join("{}={}".format(k, v) for k, v in stats.items()),
            )
        )
        if not active:
            return

        positions = sorted(TSS_cap_counter.keys())
        for TSS_obj in TSS_objs:
            site = TSS_obj.get_coords()[0]
            lo = bisect.bisect_left(positions, site - window)
            hi = bisect.bisect_right(positions, site + window)
            informative = 0.0
            marked = 0.0
            for pos in positions[lo:hi]:
                for key, w in TSS_cap_counter[pos].items():
                    run, absorb, _spliced = _cap_counter_key(key)
                    c = cap_call(run, absorb, baseline)
                    if c is None:
                        continue
                    informative += w
                    if c:
                        marked += w
            TSS_obj.set_cap_counts(informative, marked)

        # Demanding a cap needs a library known to carry the signature. Undetermined
        # (too few peaks: a spike-in or small set) leaves "auto", and a strand's own
        # contrast there is too thin to throw sites out on (uncapped SIRV reads).
        if (
            LRAA_Globals.config.get("require_cap_for_new_TSS", False)
            and LRAA_Globals.config.get("TSS_cap_signature", "auto") == "on"
        ):
            self._reject_uncapped_new_TSS(TSS_objs, window)

    def _reject_uncapped_new_TSS(self, TSS_objs, window):
        """require_cap_for_new_TSS: drop read-defined TSSs away from every guide 5'
        end that lack the cap signature (see LRAA_Globals). A site with too few
        informative reads to judge goes by require_cap_low_info_TSS."""
        cfg = LRAA_Globals.config
        guide = getattr(self, "_guide_TSS_positions", [])
        keep_low_info = cfg.get("require_cap_low_info_TSS", "reject")
        if keep_low_info not in ("reject", "keep"):
            raise ValueError(
                f"require_cap_low_info_TSS {keep_low_info!r}: reject or keep"
            )
        keep_low_info = keep_low_info == "keep"
        rejected = []
        tally = defaultdict(int)
        for TSS_obj in TSS_objs:
            site = TSS_obj.get_coords()[0]
            k = bisect.bisect_left(guide, site - window)
            at_guide = k < len(guide) and guide[k] <= site + window
            informative = getattr(TSS_obj, "_cap_informative", 0)
            marked = getattr(TSS_obj, "_cap_marked", 0)
            if informative < cfg["min_TSS_cap_informative_reads"]:
                verdict = "low_info"
            elif (
                marked >= cfg["min_new_TSS_capped_reads"]
                and marked / informative >= cfg["min_TSS_cap_frac"]
            ):
                verdict = "capped"
            else:
                verdict = "uncapped"
            keep = (
                at_guide
                or verdict == "capped"
                or (verdict == "low_info" and keep_low_info)
            )
            tally[("guide_" if at_guide else "new_") + verdict] += 1
            logger.debug(
                "TSS_CAP_VERDICT\t%s%s\t%d\t%s\t%.1f\t%.1f\t%.1f\t%s\t%s",
                self._contig_acc, self._contig_strand, site,
                "guide" if at_guide else "new", TSS_obj.get_read_support(),
                informative, marked, verdict, "keep" if keep else "reject",
            )
            if not keep:
                rejected.append(TSS_obj)
        logger.info(
            "[{}{}] cap required for new TSS: rejected {} of {} ({})".format(
                self._contig_acc, self._contig_strand, len(rejected), len(TSS_objs),
                ", ".join(f"{k}={v}" for k, v in sorted(tally.items())),
            )
        )
        if rejected:
            rejected = set(rejected)
            self._TSS_objs[:] = [t for t in self._TSS_objs if t not in rejected]

    def _collect_reference_three_prime_ends(self, reference_transcripts, contig_strand):
        """Sorted 3' cleavage coordinates that ENDORSE (waive) the internal-priming veto.

        Source is ONLY the explicit --polyA_known trusted cleavage set. As of v0.43.0 the
        reprieve no longer derives from the --gtf annotation's transcript termini: a
        structural guide (GENCODE, or a de-novo LRAA GTF from an earlier run) is not
        cleavage-validated evidence, and trusting its termini let A-rich internal-priming
        ends within +/-25 nt be re-blessed as PolyA sites (the "halo"). Seeding boundaries
        from an input GTF now happens only where it belongs -- the merge and quant-only --
        not via this veto reprieve.

        `reference_transcripts` is ignored, kept only for call/signature stability. Empty
        when --polyA_known is unset or the exemption is off, which makes every downstream
        check a cheap no-op and leaves ref-free behaviour bit-identical.
        """

        if not LRAA_Globals.config.get("spare_polyA_veto_at_known_3prime", True):
            return []

        known = LRAA_Globals.known_polyA_three_prime_ends(
            getattr(self, "_contig_acc", None), contig_strand
        )
        if not known:
            return []
        return sorted(set(known))

    def _reference_endorses_polyA_site(self, position):
        """True when the reference annotation calls a 3' end within +/-25 nt.

        The reference asserting a transcript ends here is evidence about cleavage that
        is independent of the genomic context the veto inspects, so it outranks an
        A-rich window.  Without this a read-derived candidate on an annotated 3' end is
        still vetoed -- the DCT case on chr13, where the veto discarded a site GENCODE
        calls to the base because 15 of the 20 downstream bases were T.

        Tolerance is max_dist_between_alt_polyA_sites / 2, NOT an exact coordinate
        match, for two reasons.  The compared coordinates are not equally precise: the
        annotation names a base, but `position` came from aggregate_sites_within_window,
        which reports the single most-supported read end within a 50 nt window and
        absorbs the rest, so which base it names is decided by read-level noise and one
        read can move it.  Exact equality would therefore gate the exemption on a
        coincidence rather than on agreement.  And this is the same half-window
        TranscriptFiltering.filter_internally_primed_transcripts already uses to ask the
        same question of the same annotation, so a second convention here would be a
        drift hazard for no gain.

        The cost is measured, not assumed.  On chr20, of 3,138,689 genomic positions
        both strands where the veto would fire, exact matching to a GENCODE 3' end
        waives 193 and +/-25 waives 7,644 -- 39.6x more, still 0.24% of them.
        """

        ends = getattr(self, "_reference_three_prime_ends", None)
        if not ends:
            return False

        tolerance = int(LRAA_Globals.config["max_dist_between_alt_polyA_sites"] / 2)
        i = bisect.bisect_left(ends, position - tolerance)
        return i < len(ends) and ends[i] <= position + tolerance

    def _polyA_priming_rejection_applies(self):
        """Does the internal-priming veto DELETE candidates in THIS graph?

        The SE (monoexonic) graph is built separately from the ME (spliced) one --
        build_SE_transcripts constructs its own Splice_graph with
        restrict_splice_type="SE" -- so the policy can differ between them. "always", the
        default, deletes in both. Under "spliced_only" the monoexonic graph keeps the terminus, which is the only graph
        that needs it in order for a single-exon model to end at the artifact and be
        caught by TranscriptFiltering; the spliced graph keeps deleting, so spliced
        reconstruction is unaffected.

        Unrecognised values fall back to deleting, the shipped behaviour: a typo in a
        config override must not silently loosen the filter.
        """
        mode = LRAA_Globals.config.get(
            "reject_internally_primed_polyA_sites", "always"
        )
        # Back-compatible with the boolean this key briefly was.
        if mode is True:
            mode = "always"
        elif mode is False:
            mode = "never"
        if mode == "never":
            return False
        if mode == "spliced_only":
            return self._restrict_splice_type != "SE"
        return True

    def _incorporate_PolyA_objects(
        self,
        contig_acc,
        contig_strand,
        polyA_position_counter,
        from_reads=True,
        cluster_counter=None,
    ):

        if LRAA_Globals.DEBUG:
            write_pos_counter_info(
                "__prelim_polyA_raw_counts.tsv",
                polyA_position_counter,
                contig_acc,
                contig_strand,
            )

        window = LRAA_Globals.config["max_dist_between_alt_polyA_sites"]

        PolyA_grouped_positions = aggregate_sites_within_window(
            polyA_position_counter,
            window,
            LRAA_Globals.config["min_alignments_define_polyA_site"],
            return_members=True,
        )

        n_internally_primed = 0
        n_internally_primed_kept = 0
        n_reference_spared = 0
        n_pas_provisional = 0

        spare_PAS_dominant = from_reads and LRAA_Globals.config.get(
            "polyA_IP_veto_spare_PAS_dominant", False
        )
        if spare_PAS_dominant:
            pas_motifs, pas_window = Util_funcs.resolve_polyA_signal_settings()

        for polyA_site_grouping in PolyA_grouped_positions:
            position, count, members = polyA_site_grouping
            pas_provisional = False

            # Reject a candidate whose downstream genome is itself A-rich: the oligo-dT
            # primer had a template there, so this is internal priming and not cleavage.
            #
            # This is the only genomic-context check on the path from a read's soft clip
            # to a PolyA graph vertex. Without it the site becomes an absorbing vertex --
            # in-degree or out-degree 0 on its transcript-interior side -- so no path can
            # read through it and every model overlapping the locus is truncated onto an
            # artifact. The same rule used to be applied only at transcript filtering,
            # long after the vertex had already constrained assembly.
            #
            # Read-derived candidates only. `from_reads=False` marks the coordinates
            # folded in from a reference annotation by
            # _integrate_input_transcript_structures: those are assertions about a
            # transcript rather than inferences from a soft clip, and vetoing them would
            # make a ref-guided run delete annotated 3' ends.
            if from_reads and Util_funcs.looks_internally_primed(
                self._contig_seq_str, position, contig_strand
            ):
                if self._reference_endorses_polyA_site(position):
                    # A-rich, but the reference calls a 3' end here: independent
                    # evidence of cleavage outranks genomic context.
                    n_reference_spared += 1
                elif self._polyA_priming_rejection_applies():
                    # A PAS hexamer upstream is evidence of cleavage that the A-rich
                    # downstream context cannot speak to. Such a site is kept only
                    # provisionally: _eliminate_low_support_PolyA removes it unless it
                    # is the dominant 3' end of its gene (polyA_IP_veto_spare_PAS_*).
                    if (
                        spare_PAS_dominant
                        and Util_funcs.find_polyA_signal(
                            self._contig_seq_str,
                            position,
                            contig_strand,
                            window=pas_window,
                            hexamers=pas_motifs,
                        )[0]
                        is not None
                    ):
                        pas_provisional = True
                    else:
                        n_internally_primed += 1
                        continue
                else:
                    # Deferred policy: keep the terminus so a path CAN end here, and
                    # let TranscriptFiltering.filter_internally_primed_transcripts judge
                    # the emitted model. Deleting the site instead leaves the locus with
                    # no 3' vertex, so overlapping models run past it -- measured at
                    # DGCR2, where models spanned two coverage peaks and the valley
                    # between them. Counted separately so the log distinguishes
                    # "rejected" from "kept but flagged".
                    n_internally_primed_kept += 1

            if (
                Splice_graph._site_within_window(self._PolyA_objs, position, window)
                is not None
            ):
                # See _incorporate_TSS_objects: the reads define the boundary wherever
                # they have called a site in the neighbourhood.
                continue

            if from_reads or LRAA_Globals.LRAA_MODE == "MERGE":
                site_count = count
            else:
                site_count = LRAA_Globals.config["min_alignments_define_polyA_site"]

            polyA_obj = PolyAsite(contig_acc, position, position, contig_strand, site_count)
            if from_reads and cluster_counter:
                SiteClusters.set_site_cluster_support(polyA_obj, members, cluster_counter)
            if pas_provisional:
                polyA_obj.set_pas_provisional()
                n_pas_provisional += 1
            self._PolyA_objs.append(polyA_obj)

        if from_reads:
            logger.info(
                f"[{contig_acc}{contig_strand}] PolyA sites: "
                f"{len(PolyA_grouped_positions)} candidates, "
                f"{n_internally_primed} rejected as internally primed, "
                f"{n_internally_primed_kept} A-rich but KEPT for deferred filtering, "
                f"{n_reference_spared} A-rich but spared on reference agreement, "
                f"{n_pas_provisional} A-rich with a PAS kept provisionally, "
                f"{len(PolyA_grouped_positions) - n_internally_primed} retained"
            )

        if LRAA_Globals.DEBUG:
            append_log_file("__prefilter_PolyAsite_info.bed", self._PolyA_objs)

        return

    @staticmethod
    def _merge_spans(spans):
        """Sorted, merged (lend, rend) spans (inclusive coordinates)."""
        merged = []
        for a, b in sorted(spans):
            if merged and a <= merged[-1][1] + 1:
                if b > merged[-1][1]:
                    merged[-1][1] = b
            else:
                merged.append([a, b])
        return [(a, b) for a, b in merged]

    @staticmethod
    def _guide_intronic_only_spans(input_transcripts, contig_strand):
        """Bases inside some guide intron and outside every guide exon, on the strand."""
        introns, exons = [], []
        for t in input_transcripts or []:
            if t.get_strand() != contig_strand:
                continue
            exons.extend(tuple(e) for e in t.get_exon_segments())
            introns.extend(t.get_introns())
        introns = Splice_graph._merge_spans(introns)
        exons = Splice_graph._merge_spans(exons)
        out, j = [], 0
        for a, b in introns:
            cur = a
            while j < len(exons) and exons[j][1] < a:
                j += 1
            k = j
            while k < len(exons) and exons[k][0] <= b:
                if exons[k][0] > cur:
                    out.append((cur, exons[k][0] - 1))
                cur = max(cur, exons[k][1] + 1)
                k += 1
            if cur <= b:
                out.append((cur, b))
        return out

    def _integrate_input_transcript_structures(
        self, transcripts, contig_acc, contig_strand, quant_mode=False
    ):
        """
        Fold in the reference annotations:
        - add introns where they're missing
        - add base coverage where it's missing.
        - if has TSS or PolyA info in the meta, then incorporate with evidence according to TPM val.

        """

        logger.info(
            f"[{contig_acc}{contig_strand}] Integrating input transcript structures."
        )

        TSS_evidence_counter = defaultdict(int)
        PolyA_evidence_counter = defaultdict(int)
        # In merge mode, boundary-support counts imported from GTF are coordinate-level
        # support values. Multiple transcripts within a single source GTF can share the
        # same boundary coordinate, so track max seen support per (source_gtf, coord)
        # and only add positive deltas to avoid double-count inflation.
        tss_src_coord_max_support = defaultdict(int)
        polya_src_coord_max_support = defaultdict(int)

        ## Exon Coverage and Intron Capture

        # Optional progress reporting while folding in annotations.
        show_progress = LRAA_Globals.config.get(
            "show_progress_integrate_transcripts", True
        )
        prefer_tqdm = LRAA_Globals.config.get("use_tqdm_progress", True)

        total_transcripts = None
        if (
            show_progress
            and transcripts is not None
            and hasattr(transcripts, "__len__")
        ):
            try:
                total_transcripts = len(transcripts)
            except Exception:
                total_transcripts = None
        if total_transcripts == 0:
            total_transcripts = None

        contig_tag = f"{contig_acc}{contig_strand}" if contig_strand else contig_acc
        pbar = None
        if show_progress and prefer_tqdm and total_transcripts:
            from tqdm import tqdm  # type: ignore

            pbar = tqdm(
                total=total_transcripts,
                desc=f"integrate tx [{contig_tag}]",
                unit="tx",
                leave=False,
                dynamic_ncols=True,
            )

        # Merge only: terminal exons that reach into another input's intron are
        # collected here and resolved after the loop, once every input intron is known.
        collect_overhang_termini = (
            LRAA_Globals.LRAA_MODE == "MERGE"
            and LRAA_Globals.config["fracture_splice_graph_at_input_transcript_bounds"]
            is not True
            and LRAA_Globals.config.get(
                "merge_fracture_recurrent_overhang_termini", False
            )
        )
        overhang_candidates = list()

        for transcript in transcripts:
            if pbar is not None:
                pbar.update(1)

            orient = transcript.get_orient()
            transcript_id = transcript.get_transcript_id()

            if contig_strand is not None and orient != contig_strand:
                continue

            exon_segments = transcript.get_exon_segments()
            last_rend = None

            logger.debug("Integrating transcript: {}".format(transcript))

            trans_lend, trans_rend = transcript.get_coords()

            # Note: under LRAA MERGE mode, the mp_counter is separately updated for read counts to match min novel count setting.
            #       The polyA and TSS are reconfigured here according to their min settings under MERGE mode.

            merge_TSS_counter = TSS_evidence_counter
            merge_PolyA_counter = PolyA_evidence_counter

            if transcript.has_annotated_TSS():
                TSS_coord = trans_lend if orient == "+" else trans_rend
                if LRAA_Globals.LRAA_MODE == "MERGE":
                    tss_added = False
                    tss_read_count = transcript.get_TSS_read_count()
                    if tss_read_count is not None and tss_read_count > 0:
                        try:
                            meta = transcript.get_meta()
                        except Exception:
                            meta = {}
                        src_gtf = meta.get("source_gtf", transcript.get_transcript_id())
                        src_key = (str(src_gtf), int(TSS_coord))
                        prev_support = tss_src_coord_max_support[src_key]
                        if tss_read_count > prev_support:
                            merge_TSS_counter[TSS_coord] += (
                                tss_read_count - prev_support
                            )
                            tss_src_coord_max_support[src_key] = tss_read_count
                        tss_added = True

                    if not tss_added:
                        # No recorded count on this model. Seed at the configured
                        # minimum; TPM is not consulted, see below.
                        merge_TSS_counter[TSS_coord] += LRAA_Globals.config[
                            "min_alignments_define_TSS_site"
                        ]
                else:
                    # Quant-only and ref-guided: the annotation says WHERE a site is,
                    # and what it is worth is settled at the mint in
                    # _incorporate_TSS_objects.
                    #
                    # An input GTF's TPM is deliberately not consulted to weight a
                    # boundary, here or in the MERGE fallback above: LRAA writes no TPM
                    # attribute into the gtfs these paths consume, and an imported TPM
                    # is a rate against a library this run never measured.
                    TSS_evidence_counter[TSS_coord] = LRAA_Globals.config[
                        "min_alignments_define_TSS_site"
                    ]

            if transcript.has_annotated_PolyA():
                polyA_coord = trans_rend if orient == "+" else trans_lend
                if LRAA_Globals.LRAA_MODE == "MERGE":
                    polya_added = False
                    polya_read_count = transcript.get_PolyA_read_count()
                    if polya_read_count is not None and polya_read_count > 0:
                        try:
                            meta = transcript.get_meta()
                        except Exception:
                            meta = {}
                        src_gtf = meta.get("source_gtf", transcript.get_transcript_id())
                        src_key = (str(src_gtf), int(polyA_coord))
                        prev_support = polya_src_coord_max_support[src_key]
                        if polya_read_count > prev_support:
                            merge_PolyA_counter[polyA_coord] += (
                                polya_read_count - prev_support
                            )
                            polya_src_coord_max_support[src_key] = polya_read_count
                        polya_added = True

                    if not polya_added:
                        # No recorded count on this model; see _incorporate_TSS_objects'
                        # counterpart for why TPM is not consulted.
                        merge_PolyA_counter[polyA_coord] += LRAA_Globals.config[
                            "min_alignments_define_polyA_site"
                        ]
                else:
                    PolyA_evidence_counter[polyA_coord] = LRAA_Globals.config[
                        "min_alignments_define_polyA_site"
                    ]

            if (
                LRAA_Globals.config["fracture_splice_graph_at_input_transcript_bounds"]
                is True
            ):
                self._input_transcript_lend_boundaries.add(trans_lend)
                self._input_transcript_rend_boundaries.add(trans_rend)

            if collect_overhang_termini and len(exon_segments) > 1:
                overhang_candidates.append((transcript, exon_segments, orient))

            # add coverage for exonic region
            for exon_segment in exon_segments:
                lend, rend = exon_segment
                self._input_transcript_exon_coords_itree[lend : rend + 1] = (
                    transcript_id
                )

                logger.debug("-ensuring coverage for exon: {}-{}".format(lend, rend))
                for i in range(lend, rend + 1):
                    if i > self._contig_seq_len:
                        break
                    if self._contig_base_cov[i] < 1:
                        self._contig_base_cov[i] = 1

                # add missing introns.:
                if last_rend is not None:
                    intron_lend = last_rend + 1
                    intron_rend = lend - 1
                    intron_coords_key = "{}:{}".format(intron_lend, intron_rend)

                    if intron_coords_key not in self._intron_objs:
                        intron_obj = Intron(
                            self._contig_acc, intron_lend, intron_rend, orient, 1
                        )
                        intron_obj.add_read_types(["ref_transcript"])
                        self._intron_objs[intron_coords_key] = intron_obj
                        logger.debug("adding intron {}".format(intron_coords_key))
                        self._input_transcripts_introns[intron_coords_key] = intron_obj
                    else:
                        logger.debug(
                            "intron {} already in splice graph".format(
                                intron_coords_key
                            )
                        )
                        # ensure read type represented.
                        intron_obj = self._intron_objs[intron_coords_key]
                        intron_obj.add_read_types(["ref_transcript"])
                        self._input_transcripts_introns[intron_coords_key] = intron_obj

                last_rend = rend

        # Seed TSS/PolyA vertices from the input GTF's own boundaries ONLY where that is
        # what the input is for: the merge (reconciling constituent boundaries) and
        # quant-only (the GTF is the fixed model set reads are assigned to). In DISCOVERY
        # (quant_mode=False, non-merge) the input GTF is a structural GUIDE only -- its
        # termini are not cleavage-validated, so seeding them re-introduced A-rich
        # internal-priming ends. Structure (fracturing, introns, coverage above) is
        # applied regardless; only boundary seeding is gated here. In discovery, PolyA
        # comes from reads (+ the --polyA_known veto reprieve) and TSS from reads.
        seed_input_boundaries = quant_mode or (LRAA_Globals.LRAA_MODE == "MERGE")

        if overhang_candidates:
            self._add_recurrent_overhang_fracture_points(
                overhang_candidates, TSS_evidence_counter, PolyA_evidence_counter
            )

        if (
            seed_input_boundaries
            and LRAA_Globals.config["infer_TSS"]
            and len(TSS_evidence_counter) > 0
        ):
            self._incorporate_TSS_objects(
                contig_acc, contig_strand, TSS_evidence_counter, from_reads=False
            )

        if (
            seed_input_boundaries
            and LRAA_Globals.config["infer_PolyA"]
            and len(PolyA_evidence_counter) > 0
        ):
            self._incorporate_PolyA_objects(
                contig_acc, contig_strand, PolyA_evidence_counter, from_reads=False
            )

        if pbar is not None:
            pbar.close()

        return

    def _add_recurrent_overhang_fracture_points(
        self, candidates, TSS_evidence_counter, PolyA_evidence_counter
    ):
        """Fracture the merge graph where recurrent alternative terminal exons end.

        The merge leaves fracture_splice_graph_at_input_transcript_bounds off so that
        models whose ends differ by a few bases collapse. The cost falls on a terminal
        exon that runs past another model's splice site into that model's intron: with
        no segment boundary at its end, the segment spanning the intron is only partly
        covered, _map_segment_to_graph_INITIAL/TERMINAL drops it (min_feature_frac_overlap),
        and the truncated path is absorbed as contained by the model whose intron it
        overhung. Exon-wise the model is not contained; it is an alternative first or
        last exon.

        A terminus qualifies when it lies inside an input intron that ends (starts) within
        the model's own first (last) exon, and carries no TSS/PolyA site within half the
        alt-site window -- those ends already have a node. Qualifying ends are grouped by
        side and intron chain and split into groups whose neighbours lie within half the
        window; each chain end yields at most one fracture point, from its group with the
        most distinct source GTFs, and only when that group has at least
        merge_overhang_min_sources of them. The point is the
        densest end (most ends within merge_overhang_density_radius), and of the ends in
        that radius the one nearest their median, so it is always a coordinate some input
        asserted and outlying ends do not pull it.

        A truly partial model ends inside the other model's exon, never inside its
        intron, so it does not qualify and is still absorbed.
        """

        config = LRAA_Globals.config
        min_sources = int(config.get("merge_overhang_min_sources", 2))
        radius = int(config.get("merge_overhang_density_radius", 5))
        tss_tol = int(config["max_dist_between_alt_TSS_sites"] / 2)
        polya_tol = int(config["max_dist_between_alt_polyA_sites"] / 2)
        sorted_TSS = sorted(TSS_evidence_counter.keys())
        sorted_PolyA = sorted(PolyA_evidence_counter.keys())

        def near_site(sorted_coords, coord, tol):
            i = bisect.bisect_left(sorted_coords, coord - tol)
            return i < len(sorted_coords) and sorted_coords[i] <= coord + tol

        intron_tree = itree.IntervalTree()
        for intron_obj in self._input_transcripts_introns.values():
            intron_lend, intron_rend = intron_obj.get_coords()
            intron_tree[intron_lend : intron_rend + 1] = (intron_lend, intron_rend)

        groups = defaultdict(set)  # (side, intron chain) -> {(coord, source)}
        for transcript, exon_segments, orient in candidates:
            segs = sorted(exon_segments)
            chain = tuple(
                (segs[i][1] + 1, segs[i + 1][0] - 1) for i in range(len(segs) - 1)
            )
            try:
                meta = transcript.get_meta()
            except Exception:
                meta = {}
            source = str(meta.get("source_gtf", transcript.get_transcript_id()))

            for side in ("left", "right"):
                if side == "left":
                    coord = segs[0][0]
                    overhangs = any(
                        iv.data[1] < segs[0][1] for iv in intron_tree[coord]
                    )
                else:
                    coord = segs[-1][1]
                    overhangs = any(
                        iv.data[0] > segs[-1][0] for iv in intron_tree[coord]
                    )
                if not overhangs:
                    continue

                if (side == "left") == (orient == "+"):
                    if transcript.has_annotated_TSS() or near_site(
                        sorted_TSS, coord, tss_tol
                    ):
                        continue
                    tol = tss_tol
                else:
                    if transcript.has_annotated_PolyA() or near_site(
                        sorted_PolyA, coord, polya_tol
                    ):
                        continue
                    tol = polya_tol

                groups[(side, chain, tol)].add((coord, source))

        num_added = 0
        for (side, chain, tol), ends in groups.items():
            ends = sorted(ends)
            clusters = [[ends[0]]]
            for end in ends[1:]:
                if end[0] - clusters[-1][-1][0] <= tol:
                    clusters[-1].append(end)
                else:
                    clusters.append([end])

            # One fracture point per chain end. Same-chain paths whose overhangs nest
            # are sub-paths of one another, so every extra point would only be absorbed
            # by the outermost one -- which would then set the reported end from
            # whichever stray pair of inputs reached furthest. Keep the group most
            # sources agree on (then more ends, then the tighter span).
            def qualifies(cluster):
                return len({src for _, src in cluster}) >= min_sources

            def group_rank(cluster):
                span = cluster[-1][0] - cluster[0][0]
                return (
                    qualifies(cluster),
                    len({src for _, src in cluster}),
                    len(cluster),
                    -span,
                )

            best_cluster = max(clusters, key=group_rank)
            for cluster in [best_cluster]:
                if not qualifies(cluster):
                    continue
                coords = [c for c, _ in cluster]
                density = {
                    x: sum(1 for c in coords if abs(c - x) <= radius)
                    for x in set(coords)
                }
                best = max(density.values())
                group_median = statistics.median(coords)
                peak = min(
                    (x for x in density if density[x] == best),
                    key=lambda x: (abs(x - group_median), x),
                )
                core = [c for c in coords if abs(c - peak) <= radius]
                core_median = statistics.median(core)
                point = min(core, key=lambda c: (abs(c - core_median), c))

                if side == "left":
                    self._input_transcript_lend_boundaries.add(point)
                else:
                    self._input_transcript_rend_boundaries.add(point)
                num_added += 1
                logger.debug(
                    "recurrent overhang fracture at {} ({} end; {} sources, {} ends)".format(
                        point, side, len({src for _, src in cluster}), len(cluster)
                    )
                )

        logger.info(
            f"[{self._contig_acc}{self._contig_strand}] added {num_added} recurrent "
            f"overhang-terminus fracture points (min sources {min_sources})"
        )

    def _incorporate_TSS(self):

        contig_acc = self._contig_acc
        contig_strand = self._contig_strand
        assert contig_strand in ("+", "-")
        sg = self._splice_graph

        for TSS_obj in self._TSS_objs:

            sg.add_node(TSS_obj)

            TSS_coord, _ = TSS_obj.get_coords()
            exon_intervals = self.get_overlapping_exon_segments(
                TSS_coord, TSS_coord, min_frac_feature_overlap=0.0
            )
            logger.debug("TSS {} overlaps {}".format(TSS_obj, exon_intervals))
            assert (
                len(exon_intervals) <= 1
            ), "Error, TSS {} overlaps multiple intervals: {}".format(
                TSS_obj, exon_intervals
            )

            if len(exon_intervals) == 0:
                logger.warning(
                    "TSS {} candidate has no exon overlap in the splice graph.".format(
                        TSS_obj
                    )
                )
                continue

            exon_interval = exon_intervals[0]
            # split exon interval at TSS
            exon_lend, exon_rend = exon_interval.get_coords()

            exon_coverage = exon_interval.get_read_support()

            exon_predecessors = sg.predecessors(exon_interval)
            exon_successors = sg.successors(exon_interval)

            if contig_strand == "+" and exon_lend == TSS_coord:
                # just add edge
                logger.debug(
                    "Prefixing TSS {} to exon {}".format(TSS_obj, exon_interval)
                )
                sg.add_edge(TSS_obj, exon_interval)

            elif contig_strand == "-" and exon_rend == TSS_coord:
                # just add edge
                logger.debug(
                    "Postfixing TSS {} to exon {}".format(TSS_obj, exon_interval)
                )
                sg.add_edge(exon_interval, TSS_obj)
            else:
                # must split exon:

                if contig_strand == "+":
                    break_lend, break_rend = TSS_coord - 1, TSS_coord
                else:
                    break_lend, break_rend = TSS_coord, TSS_coord + 1

                new_split_exon_left = Exon(
                    contig_acc,
                    exon_lend,
                    break_lend,
                    contig_strand,
                    self._get_mean_coverage(exon_lend, break_lend),
                )
                for exon_predecessor in exon_predecessors:
                    sg.add_edge(exon_predecessor, new_split_exon_left)

                new_split_exon_right = Exon(
                    contig_acc,
                    break_rend,
                    exon_rend,
                    contig_strand,
                    self._get_mean_coverage(break_rend, exon_rend),
                )
                for exon_successor in exon_successors:
                    sg.add_edge(new_split_exon_right, exon_successor)

                sg.add_edge(new_split_exon_left, new_split_exon_right)

                if contig_strand == "+":
                    sg.add_edge(TSS_obj, new_split_exon_right)
                else:
                    sg.add_edge(new_split_exon_left, TSS_obj)

                # remove interval that got split.
                sg.remove_node(exon_interval)
                self._itree_exon_segments.remove(
                    itree.Interval(exon_lend, exon_rend + 1, exon_interval)
                )
                self._itree_exon_segments[exon_lend : break_lend + 1] = (
                    new_split_exon_left
                )
                self._itree_exon_segments[break_rend : exon_rend + 1] = (
                    new_split_exon_right
                )

                logger.debug(
                    "TSS incorporation: Split {} into {} and {}".format(
                        exon_interval, new_split_exon_left, new_split_exon_right
                    )
                )

        return

    def _incorporate_PolyAsites(self):

        contig_acc = self._contig_acc
        contig_strand = self._contig_strand
        assert contig_strand in ("+", "-")
        sg = self._splice_graph

        for polyA_obj in self._PolyA_objs:

            sg.add_node(polyA_obj)

            polyA_coord, _ = polyA_obj.get_coords()
            exon_intervals = self.get_overlapping_exon_segments(
                polyA_coord, polyA_coord, min_frac_feature_overlap=0.0
            )
            logger.debug("PolyA {} overlaps {}".format(polyA_obj, exon_intervals))
            assert (
                len(exon_intervals) <= 1
            ), "Error, PolyA {} overlaps multiple exon intervals: {}".format(
                polyA_obj, exon_intervals
            )

            if len(exon_intervals) == 0:
                logger.warning(
                    "Warning, polyA site {} no longer overlaps an exon candidate in the graph".format(
                        polyA_obj
                    )
                )
                continue

            exon_interval = exon_intervals[0]
            # split exon interval at TSS
            exon_lend, exon_rend = exon_interval.get_coords()

            exon_coverage = exon_interval.get_read_support()

            exon_predecessors = sg.predecessors(exon_interval)
            exon_successors = sg.successors(exon_interval)

            if contig_strand == "+" and exon_rend == polyA_coord:
                # just add edge
                logger.debug(
                    "Postfixing polyA {} to exon {}".format(polyA_obj, exon_interval)
                )
                sg.add_edge(exon_interval, polyA_obj)

            elif contig_strand == "-" and exon_lend == polyA_coord:
                # just add edge
                logger.debug(
                    "Prefixing polyA {} to exon {}".format(polyA_obj, exon_interval)
                )
                sg.add_edge(polyA_obj, exon_interval)
            else:
                # must split exon:

                if contig_strand == "+":
                    break_lend, break_rend = polyA_coord, polyA_coord + 1
                else:
                    break_lend, break_rend = polyA_coord - 1, polyA_coord

                new_split_exon_left = Exon(
                    contig_acc,
                    exon_lend,
                    break_lend,
                    contig_strand,
                    self._get_mean_coverage(exon_lend, break_lend),
                )
                for exon_predecessor in exon_predecessors:
                    sg.add_edge(exon_predecessor, new_split_exon_left)

                new_split_exon_right = Exon(
                    contig_acc,
                    break_rend,
                    exon_rend,
                    contig_strand,
                    self._get_mean_coverage(break_rend, exon_rend),
                )
                for exon_successor in exon_successors:
                    sg.add_edge(new_split_exon_right, exon_successor)

                sg.add_edge(new_split_exon_left, new_split_exon_right)

                if contig_strand == "+":
                    sg.add_edge(new_split_exon_left, polyA_obj)
                else:
                    sg.add_edge(polyA_obj, new_split_exon_right)

                # remove interval that got split.
                sg.remove_node(exon_interval)
                self._itree_exon_segments.remove(
                    itree.Interval(exon_lend, exon_rend + 1, exon_interval)
                )
                self._itree_exon_segments[exon_lend : break_lend + 1] = (
                    new_split_exon_left
                )
                self._itree_exon_segments[break_rend : exon_rend + 1] = (
                    new_split_exon_right
                )

                logger.debug(
                    "PolyA incorporation: Split {} into {} and {}".format(
                        exon_interval, new_split_exon_left, new_split_exon_right
                    )
                )

    def _get_introns_matching_splicing_consensus(self, alignment_segments):

        genome_seq = self._contig_seq_str

        contig_acc = self.get_contig_acc()
        contig_strand = self.get_contig_strand()

        top_strand_agreement_count = 0
        bottom_strand_agreement_count = 0

        introns_list = list()

        num_introns_with_splice_signals = 0
        num_introns_conflicting_splice_signals = 0

        for i in range(len(alignment_segments) - 1):
            seg_left_rend = alignment_segments[i][1]  # exon coord not inclusive
            seg_right_lend = alignment_segments[i + 1][0]  # exon coord inclusive

            intron_lend = seg_left_rend + 1
            intron_rend = seg_right_lend - 1

            if not LRAA_Globals.config["require_canonical_splice_motif"]:
                # The read's strand was decided upstream (e.g. PASA's spliced_orient),
                # so the junction is taken on the strand the graph is built for,
                # whatever its motif.
                introns_list.append((intron_lend, intron_rend, contig_strand))
                continue

            splice_type = Intron.check_canonical_splicing(
                intron_lend, intron_rend, genome_seq
            )

            if splice_type is not None:
                num_introns_with_splice_signals += 1
                if splice_type == contig_strand:
                    introns_list.append((intron_lend, intron_rend, splice_type))

                else:
                    num_introns_conflicting_splice_signals += 1
                    self._junctions_rejected_wrong_strand.add(
                        (intron_lend, intron_rend)
                    )
                    logger.debug(
                        "Splice type for intron {}:{}-{}[{}] is not consistent with read alignment orientation: {}".format(
                            contig_acc,
                            intron_lend,
                            intron_rend,
                            splice_type,
                            contig_strand,
                        )
                    )
            else:
                # Canonical in neither orientation, so no strand can be inferred and the
                # junction is not admitted. Recorded because a read whose junctions are all
                # rejected has no path through the graph, making its locus unrepresentable.
                self._junctions_rejected_no_motif.add((intron_lend, intron_rend))
                logger.debug(
                    "No canonical splice motif for intron {}:{}-{}; not admitted".format(
                        contig_acc, intron_lend, intron_rend
                    )
                )

        # logger.debug("Of the {} intron candidates, {} = {:.1f} % have conflicting orientation to contig.".format(
        #    num_introns_with_splice_signals,
        #    num_introns_conflicting_splice_signals,
        #    num_introns_conflicting_splice_signals/(num_introns_with_splice_signals+0.001)*100))

        return introns_list

    def _build_draft_splice_graph(self):

        ## do some intron pruning
        self._prune_likely_false_introns()

        ## segment genome coverage
        exon_segments = self._segment_exon_by_coverage_n_splicing()

        draft_splice_graph = nx.DiGraph()

        ## add intron nodes.
        lend_to_intron = defaultdict(list)
        rend_to_intron = defaultdict(list)

        for intron in self._intron_objs.values():
            intron_lend, intron_rend = intron.get_coords()
            count = intron.get_read_support()

            lend_to_intron[intron_lend].append(intron)
            rend_to_intron[intron_rend].append(intron)

            draft_splice_graph.add_node(intron)

        ## add exon nodes and connect to introns.
        ## also connect adjacent exon segments.

        prev_exon_obj = None
        for exon in exon_segments:
            exon_lend, exon_rend = exon

            exon_mean_cov = self._get_mean_coverage(exon_lend, exon_rend)

            exon_obj = Exon(
                self._contig_acc,
                exon_lend,
                exon_rend,
                self._contig_strand,
                exon_mean_cov,
            )

            draft_splice_graph.add_node(exon_obj)

            # connect adjacent exon segments.
            if prev_exon_obj is not None:
                if prev_exon_obj._rend + 1 == exon_obj._lend:
                    # adjacent segments.
                    draft_splice_graph.add_edge(prev_exon_obj, exon_obj)

            prev_exon_obj = exon_obj

            ## connect to introns where appropriate
            candidate_splice_left = exon_lend - 1
            if candidate_splice_left in rend_to_intron:
                introns = rend_to_intron[candidate_splice_left]
                for intron_obj in introns:
                    draft_splice_graph.add_edge(intron_obj, exon_obj)

            candidate_splice_right = exon_rend + 1
            if candidate_splice_right in lend_to_intron:
                introns = lend_to_intron[candidate_splice_right]
                for intron_obj in lend_to_intron[candidate_splice_right]:
                    draft_splice_graph.add_edge(exon_obj, intron_obj)

        self._splice_graph = draft_splice_graph

        return

    def _prune_likely_false_introns(self):

        self._prune_introns_too_long()
        self._prune_unclean_introns()
        self._prune_spurious_introns_shared_boundary("left")
        self._prune_spurious_introns_shared_boundary("right")

    def _prune_unclean_introns(self):
        """Remove minor introns that too few reads align cleanly across.

        An intron is removed when fewer than junction_clean_min_reads of its reads are clean at
        the junction (JunctionQuality.py) and its read support is below
        junction_clean_max_locus_ratio of the highest among the introns overlapping it (0: no
        locus condition), not counting introns that span it with more than
        junction_clean_container_margin_nt to spare on both sides. Input-GTF introns are kept. Runs before the low-frequency intron
        rules, so an intron removed here cannot be kept by min_reads_retain_alt_intron.
        """
        clean_counts = self._intron_clean_read_counts
        min_clean = LRAA_Globals.config["junction_clean_min_reads"]
        if clean_counts is None or min_clean <= 0:
            return

        max_locus_ratio = LRAA_Globals.config["junction_clean_max_locus_ratio"]
        locus_ratios = (
            JunctionQuality.locus_support_ratios(
                [
                    (*intron.get_coords(), intron.get_read_support())
                    for intron in self._intron_objs.values()
                ],
                container_margin=LRAA_Globals.config["junction_clean_container_margin_nt"],
            )
            if max_locus_ratio > 0
            else None
        )

        unclean = list()
        for intron in self._intron_objs.values():
            if intron.has_read_type("ref_transcript"):
                continue
            coords = tuple(intron.get_coords())
            if clean_counts.get(coords, 0) >= min_clean:
                continue
            if locus_ratios is not None and locus_ratios[coords] >= max_locus_ratio:
                continue
            unclean.append(intron)

        logger.info(
            "[{}{}] junction quality: removing {} of {} introns with < {} clean reads".format(
                self._contig_acc,
                self._contig_strand,
                len(unclean),
                len(self._intron_objs),
                min_clean,
            )
        )
        if unclean:
            self.purge_introns_from_splice_graph(unclean)

    def _prune_introns_too_long(self):

        introns_too_long = list()

        for intron in self._intron_objs.values():
            if intron.has_read_type("ref_transcript"):
                # retain ref introns
                continue

            intron_lend, intron_rend = intron.get_coords()
            intron_len = abs(intron_rend - intron_lend) + 1
            if intron_len > LRAA_Globals.config["max_intron_length"]:
                logger.info(
                    "intron {} exceeds max intron len: {}, targeting removal from splice graph".format(
                        str(intron), LRAA_Globals.config["max_intron_length"]
                    )
                )
                introns_too_long.append(intron)

        if len(introns_too_long) > 0:
            self.purge_introns_from_splice_graph(introns_too_long)

        return

    def _retain_alt_intron_on_read_support(self, intron, dominant_support):
        if self._quant_mode:
            return False
        min_reads = LRAA_Globals.config["min_reads_retain_alt_intron"]
        support = (
            self._intron_best_chain_support.get(tuple(intron.get_coords()), 0)
            if LRAA_Globals.config["retain_alt_intron_requires_shared_chain"]
            else intron.get_read_support()
        )
        return min_reads > 0 and support >= max(
            min_reads,
            LRAA_Globals.config["min_frac_retain_alt_intron"] * dominant_support,
        )

    def _prune_spurious_introns_shared_boundary(self, left_or_right):

        idx = 0 if left_or_right == "left" else 1

        other_idx = 1 if idx == 0 else 0  # the opposite

        introns_shared_coord = defaultdict(list)

        for intron in self._intron_objs.values():
            intron_coord = intron.get_coords()[idx]
            introns_shared_coord[intron_coord].append(intron)

        introns_to_delete = set()

        # see if there are relatively poorly supported junctions
        for intron_list in introns_shared_coord.values():
            # sort by support so we can quickly access the top-supported intron
            intron_list = sorted(intron_list, key=lambda x: x.get_read_support())
            most_supported_intron = intron_list[-1]
            most_supported_intron_abundance = most_supported_intron.get_read_support()

            # total support for all introns sharing this boundary (more intuitive denominator)
            total_shared_boundary_support = sum(
                i.get_read_support() for i in intron_list
            )

            # iterate all but keep the top for comparison; we still consider pruning the alts
            for alt_intron in intron_list[:-1]:

                assert (
                    alt_intron != most_supported_intron
                    and alt_intron.get_coords() != most_supported_intron.get_coords()
                )

                assert (
                    alt_intron.get_coords()[idx]
                    == most_supported_intron.get_coords()[idx]
                )

                assert (
                    alt_intron.get_coords()[other_idx]
                    != most_supported_intron.get_coords()[other_idx]
                )

                assert (
                    alt_intron.get_read_support()
                    <= most_supported_intron.get_read_support()
                )

                if alt_intron.has_read_type("ref_transcript"):
                    # retaining ref introns
                    continue

                alt_intron_abundance = alt_intron.get_read_support()
                # relative to total support at this shared boundary (preferred)
                alt_intron_rel_of_total = (
                    alt_intron_abundance / total_shared_boundary_support
                    if total_shared_boundary_support > 0
                    else 0
                )
                # legacy-style relative to the top-supported intron (kept for safety)
                alt_intron_rel_of_top = (
                    alt_intron_abundance / most_supported_intron_abundance
                    if most_supported_intron_abundance > 0
                    else 0
                )

                delta_other_boundary = abs(
                    most_supported_intron.get_coords()[other_idx]
                    - alt_intron.get_coords()[other_idx]
                )

                # prune if the alternative is below threshold by either definition
                if (
                    alt_intron_rel_of_total < Splice_graph._min_alt_splice_freq
                    or alt_intron_rel_of_top < Splice_graph._min_alt_splice_freq
                ) and not self._retain_alt_intron_on_read_support(
                    alt_intron, most_supported_intron_abundance
                ):
                    logger.debug(
                        "alt intron: {} has rel_of_total: {:.4f}, rel_of_top: {:.4f} < min_alt_splice_freq: {:.4f} -> purge".format(
                            alt_intron,
                            alt_intron_rel_of_total,
                            alt_intron_rel_of_top,
                            Splice_graph._min_alt_splice_freq,
                        )
                    )
                    introns_to_delete.add(alt_intron)

                # check for splice site aggregation if low per_id alignments allowed
                elif (
                    LRAA_Globals.config["aggregate_adjacent_splice_boundaries"] is True
                    and delta_other_boundary
                    <= LRAA_Globals.config["aggregate_splice_boundary_dist"]
                    # PROTOTYPE: only aggregate a near-adjacent boundary when the
                    # alternative is substantially the weaker of the pair. The
                    # distance test alone is support-blind, so a near-tie such as
                    # 464 vs 465 reads three bases apart lost the alternative
                    # outright. Separate key from min_alt_splice_freq (0.03): that
                    # floor governs all alt junctions at a shared boundary, this one
                    # governs only the near-adjacent aggregation branch, which the
                    # 0.03 test has already passed by the time control reaches here.
                    #
                    # The bound is INCLUSIVE, and that is load-bearing. Support ties are
                    # explicitly permitted upstream (the assert above is <=), so an
                    # equal-support alternative has alt_rel_of_top == 1.0 exactly. With
                    # a strict <, the default of 1.0 would SPARE those ties while the
                    # old distance-only branch purged them -- so 1.0 would not be the
                    # no-op it is documented as. Since alt support can never exceed the
                    # top's, <= 1.0 is always true and the branch is unconditional at
                    # the default, which is exactly the legacy behaviour.
                    and alt_intron_rel_of_top
                    <= LRAA_Globals.config.get(
                        "aggregate_splice_boundary_max_rel_support", 0.2
                    )
                ):
                    logger.debug(
                        "alt intron: {} is within aggregation distance ({} < {})  of {} and will be purged".format(
                            alt_intron,
                            delta_other_boundary,
                            LRAA_Globals.config["aggregate_splice_boundary_dist"],
                            most_supported_intron,
                        )
                    )
                    introns_to_delete.add(alt_intron)

        logger.info(
            f"[{self._contig_acc}{self._contig_strand}] removing {len(introns_to_delete)} low frequency introns with shared {left_or_right} coord"
        )

        self.purge_introns_from_splice_graph(introns_to_delete)

        return

    def purge_introns_from_splice_graph(self, introns_to_delete):

        introns_remove_from_splice_graph = set()

        for intron in introns_to_delete:
            intron_coords = intron.get_coords()
            intron_key = "{}:{}".format(intron_coords[0], intron_coords[1])
            intron_obj = self._intron_objs[intron_key]
            if intron_obj.has_read_type("ref_transcript"):
                logger.debug(
                    "-retaining intron {} as having ref_transcript support".format(
                        str(intron_obj)
                    )
                )
            else:
                logger.debug(
                    "removing intron: {} {}".format(
                        intron_key, self._intron_objs[intron_key]
                    )
                )
                del self._intron_objs[intron_key]
                introns_remove_from_splice_graph.add(intron)

        # remove from splice graph altogether.
        if self._splice_graph is not None:
            for intron in introns_remove_from_splice_graph:
                if intron in self._splice_graph:
                    self._splice_graph.remove_node(intron)

        return

    def _prune_weak_splice_neighboring_segments(self):

        #                    I
        #              _____________
        #             /             \
        #   *********/****       ****\************
        #       A       B         C      D
        #

        coverage_window_length = 10  # maybe make this configurable.
        pseudocount = 1

        introns_to_delete = set()

        ofh = None
        if LRAA_Globals.DEBUG:
            ofh = open("__splice_neighbor_cov_ratios.dat", "a")

        for intron in self._intron_objs.values():
            lend, rend = intron.get_coords()
            intron_abundance = intron.get_read_support()

            A_mean_cov = self._get_mean_coverage(
                lend - coverage_window_length, lend - 1
            )
            B_mean_cov = self._get_mean_coverage(lend, lend + coverage_window_length)

            ratio_B_A = (B_mean_cov + pseudocount) / (A_mean_cov + pseudocount)

            C_mean_cov = self._get_mean_coverage(rend - coverage_window_length, rend)
            D_mean_cov = self._get_mean_coverage(
                rend + 1, rend + coverage_window_length
            )

            ratio_C_D = (C_mean_cov + pseudocount) / (D_mean_cov + pseudocount)

            if LRAA_Globals.DEBUG:
                ofh.write(
                    "{}".format(lend)
                    + "\tI:{}".format(intron_abundance)
                    + "\tA:{:.3f}".format(A_mean_cov)
                    + "\tB:{:.3f}".format(B_mean_cov)
                    + "\tB/A:{:.3f}".format(ratio_B_A)
                    + "\n{}".format(rend)
                    + "\tC:{:.3f}".format(C_mean_cov)
                    + "\tD:{:.3f}".format(D_mean_cov)
                    + "\tC/D:{:.3f}".format(ratio_C_D)
                )

        return

    def _get_mean_coverage(self, start, end):

        cov_sum = 0
        cov_len = 0

        for i in range(start, end + 1):
            if i >= 0 and i < len(self._contig_base_cov):
                cov_len += 1
                cov_sum += self._contig_base_cov[i]

        if cov_len > 0:
            mean_cov = cov_sum / cov_len
            return mean_cov
        else:
            logger.warning(
                "coverage requested to position {} extends beyond length of contig {}".format(
                    end, self._contig_acc
                )
            )
            return 0

    def _segment_exon_by_coverage_n_splicing(self):

        left_splice_sites = set()
        right_splice_sites = set()

        for intron in self._intron_objs.values():
            lend, rend = intron.get_coords()
            left_splice_sites.add(lend)
            right_splice_sites.add(rend)

        exon_segments = list()
        exon_seg_start = None
        for i in range(1, len(self._contig_base_cov)):
            if exon_seg_start is None:
                if self._contig_base_cov[i]:
                    # start new exon segment
                    exon_seg_start = i
            else:
                # handle current segment
                if self._contig_base_cov[i] == 0:
                    # stop segment, add to seg list
                    exon_segments.append([exon_seg_start, i - 1])
                    exon_seg_start = None

            # splice breakpoint logic
            if (
                i + 1 in left_splice_sites
                or i + 1 in self._input_transcript_lend_boundaries
            ):
                if exon_seg_start is not None:
                    exon_segments.append([exon_seg_start, i])
                exon_seg_start = None

            if i in right_splice_sites or i in self._input_transcript_rend_boundaries:
                if exon_seg_start is not None:
                    exon_segments.append([exon_seg_start, i])
                exon_seg_start = None

        # get last one if it runs off to the end of the contig
        if exon_seg_start is not None:
            # -1 because the coverage array is sized contig_len + 1 (:493) so that
            # position p lives at index p, which makes its LAST valid position
            # len - 1, not len. The loop above never trips over this: it visits
            # i = 1..contig_len and every close inside it uses i or i - 1. Only this
            # tail case, reached when coverage is still open as the scan runs out of
            # array, used the array's length as a coordinate -- producing an exon
            # node one base past the contig and a GTF record no consumer can
            # validate.
            #
            # Latent until the merge tool: with
            # fracture_splice_graph_at_input_transcript_bounds ON (the default), an
            # input transcript's rend is a registered boundary and :1817 closes the
            # segment there first. merge_LRAA_GTFs.py turns that off (:218), so a
            # model reaching the contig's last base fell through to here. MEASURED
            # on a 5,000 bp contig: an input model spanning 1-5000 merged to 1-5001,
            # while an interior model at 1000-2000 was unaffected either way.
            exon_segments.append([exon_seg_start, len(self._contig_base_cov) - 1])

        if LRAA_Globals.DEBUG:
            # write exon list to file
            with open("__exon_regions.init.bed", "a") as ofh:
                for segment in exon_segments:
                    ofh.write(
                        "\t".join(
                            [self._contig_acc, str(segment[0] - 1), str(segment[1] + 1)]
                        )
                        + "\n"
                    )

            with open("__introns.init.bed", "a") as ofh:
                for intron in self._intron_objs.values():
                    intron_lend, intron_rend = intron.get_coords()
                    intron_support = intron.get_read_support()

                    ofh.write(
                        "\t".join(
                            [
                                self._contig_acc,
                                str(intron_lend),
                                str(intron_rend),
                                "{}-{}".format(intron_lend, intron_rend),
                                str(intron_support),
                            ]
                        )
                        + "\n"
                    )

        return exon_segments

    def _prune_lowly_expressed_intron_overlapping_exon_segments(self):

        draft_splice_graph = self._splice_graph

        intron_objs = list()
        exon_segment_objs = list()

        for node in draft_splice_graph:
            if type(node) == Intron:
                intron_objs.append(node)
            elif type(node) == Exon:
                exon_segment_objs.append(node)
            else:
                raise RuntimeError(
                    "Error, not identifying node: {} as Exon or Intron type - instead {} ".format(
                        node, type(node)
                    )
                )

        # store splice junction coordinates.
        splice_coords = set()
        for intron_obj in intron_objs:
            lend, rend = intron_obj.get_coords()
            splice_coords.add(lend)
            splice_coords.add(rend)

        # build interval tree for exon segments.

        exon_itree = itree.IntervalTree()
        for exon_seg in exon_segment_objs:
            exon_lend, exon_rend = exon_seg.get_coords()
            exon_itree[exon_lend : exon_rend + 1] = exon_seg

        exons_to_purge = set()

        # min_alt_unspliced_freq <= 0 disables this pruning: no exon segment can fall
        # below a zero fraction of its intron's support.
        if Splice_graph._min_alt_unspliced_freq <= 0:
            min_intron_cov_for_filtering = float("inf")
        else:
            min_intron_cov_for_filtering = 1 / Splice_graph._min_alt_unspliced_freq + 1

        # progress logging controls
        _progress_interval = float(
            LRAA_Globals.config.get("prune_introns_progress_interval_sec", 0) or 0
        )
        _last_prog_t = time.time()
        _total_introns = len(intron_objs)
        _processed_introns = 0

        for intron in intron_objs:

            if intron.get_read_support() < min_intron_cov_for_filtering:
                continue
            if (
                intron.get_feature_length()
                > Splice_graph._max_intron_length_for_exon_segment_filtering
            ):
                continue

            intron_lend, intron_rend = intron.get_coords()
            overlapping_exon_segs = exon_itree[intron_lend : intron_rend + 1]
            # print("Intron: {}".format(intron))

            for overlapping_exon_seg_iv in overlapping_exon_segs:
                # print("\toverlaps: {}".format(overlapping_exon_seg))

                overlapping_exon_seg = overlapping_exon_seg_iv.data

                # see if connected by an intron
                exon_lend, exon_rend = overlapping_exon_seg.get_coords()
                if exon_lend - 1 in splice_coords or exon_rend + 1 in splice_coords:
                    continue

                if (
                    float(overlapping_exon_seg.get_read_support())
                    / float(intron.get_read_support())
                    < Splice_graph._min_alt_unspliced_freq
                ):
                    logger.debug(
                        "-pruning {} as has exon_read_support:{} / intron_read_support:{} < min_alt_unspliced_freq: {}".format(
                            overlapping_exon_seg,
                            overlapping_exon_seg.get_read_support(),
                            intron.get_read_support(),
                            Splice_graph._min_alt_unspliced_freq,
                        )
                    )
                    exons_to_purge.add(overlapping_exon_seg)

            # periodic progress log
            _processed_introns += 1
            if _progress_interval > 0:
                _now = time.time()
                if _now - _last_prog_t >= _progress_interval:
                    try:
                        frac = _processed_introns / max(_total_introns, 1)
                        logger.info(
                            f"[{self._contig_acc}{self._contig_strand}] [prune:exon-overlap] introns {_processed_introns}/{_total_introns} ({frac*100:.2f}%) candidates_to_purge={len(exons_to_purge)}"
                        )
                    except Exception:
                        pass
                    _last_prog_t = _now

        # retain exons of input transcripts
        exons_to_retain = set()
        for exon in exons_to_purge:
            lend, rend = exon.get_coords()
            if len(self._input_transcript_exon_coords_itree[lend : rend + 1]) > 0:
                logger.debug(
                    "Retaining exon segment {}-{} due to overlap with input transcript exon segment".format(
                        lend, rend
                    )
                )
                exons_to_retain.add(exon)

        if exons_to_retain:
            exons_to_purge = exons_to_purge - exons_to_retain

        logger.info(
            "[%s%s] -removing %d lowly expressed exon segments based on intron overlap",
            self.get_contig_acc(),
            self.get_contig_strand(),
            len(exons_to_purge),
        )
        if exons_to_purge:
            draft_splice_graph.remove_nodes_from(exons_to_purge)

        if LRAA_Globals.DEBUG:
            exons_to_purge = list(exons_to_purge)
            exons_to_purge = sorted(exons_to_purge, key=lambda x: x._lend)
            with open("__exon_segments_to_purge.bed", "a") as ofh:
                for exon in exons_to_purge:
                    ofh.write(exon.get_bed_row(pad=1) + "\n")

        return

    def _prune_disconnected_introns(self):

        draft_splice_graph = self._splice_graph

        introns_to_remove = list()
        for node in draft_splice_graph:
            if type(node) == Intron:
                ## check it has at least one parent and one child
                if (
                    len(list(draft_splice_graph.predecessors(node))) == 0
                    or len(list(draft_splice_graph.successors(node))) == 0
                ):

                    introns_to_remove.append(node)

        logger.info(
            f"[{self._contig_acc}{self._contig_strand}] -pruning {len(introns_to_remove)} now disconnected introns"
        )

        if LRAA_Globals.DEBUG:
            with open("__pruned_disconnected_introns.bed", "a") as ofh:
                for intron in introns_to_remove:
                    ofh.write(intron.get_bed_row(pad=1) + "\n")

        # remove introns
        for intron_to_remove in introns_to_remove:
            intron_lend, intron_rend = intron_to_remove.get_coords()
            intron_token = "{}:{}".format(intron_lend, intron_rend)
            del self._intron_objs[intron_token]

        draft_splice_graph.remove_nodes_from(introns_to_remove)

        return

    def get_exon_predecessor(self, exon_node):
        assert type(exon_node) == Exon

        predecessors = self._splice_graph.predecessors(exon_node)

        exon_predecessors = list()

        for pred in predecessors:
            if type(pred) == Exon:
                exon_predecessors.append(pred)

        assert len(exon_predecessors) <= 1

        if len(exon_predecessors) == 1:
            return exon_predecessors[0]
        else:
            return None

    def get_exon_successor(self, exon_node):
        assert type(exon_node) == Exon

        successors = self._splice_graph.successors(exon_node)

        exon_successors = list()

        for succ in successors:
            if type(succ) == Exon:
                exon_successors.append(succ)

        assert len(exon_successors) <= 1

        if len(exon_successors) == 1:
            return exon_successors[0]
        else:
            return None

    def get_introns_attached_to_exon(self, exon_node):
        assert type(exon_node) == Exon

        attached_introns = set()
        for node in self._splice_graph.predecessors(exon_node):
            if type(node) == Intron:
                attached_introns.add(node)

        for node in self._splice_graph.successors(exon_node):
            if type(node) == Intron:
                attached_introns.add(node)

        return attached_introns

    def _prune_low_support_introns(self):

        draft_splice_graph = self._splice_graph

        introns_to_prune = set()

        # progress logging controls
        _progress_interval = float(
            LRAA_Globals.config.get("prune_introns_progress_interval_sec", 0) or 0
        )
        _last_prog_t = time.time()
        _exon_islands_processed = 0

        for node in draft_splice_graph:
            # walk each exon island, capture all linked introns

            if type(node) == Exon and self.get_exon_predecessor(node) is None:

                logger.debug("INIT EXON FOUND: {}".format(node))

                incidental_introns = self.get_introns_attached_to_exon(node)

                logger.debug(
                    "INIT EXON incidental introns: {}".format(incidental_introns)
                )

                next_exon = self.get_exon_successor(node)
                while next_exon is not None:

                    logger.debug("NEXT Exon found: {}".format(next_exon))

                    next_incidental_introns = self.get_introns_attached_to_exon(
                        next_exon
                    )
                    if len(next_incidental_introns) > 0:
                        logger.debug(
                            "NEXT incidental introns: {}".format(
                                next_incidental_introns
                            )
                        )
                        incidental_introns.update(next_incidental_introns)

                    next_exon = self.get_exon_successor(next_exon)

                # prune introns in group according to min alt splice freq
                if len(incidental_introns) > 1:
                    logger.debug(
                        "-evaluating {} introns in exon island for intron pruning".format(
                            len(incidental_introns)
                        )
                    )
                    incidental_introns = sorted(
                        incidental_introns,
                        key=lambda x: x.get_read_support(),
                        reverse=True,
                    )
                    top_support = incidental_introns[0].get_read_support()
                    logger.debug(
                        "-top supported intron in exon island has {} read support".format(
                            top_support
                        )
                    )
                    for i in range(1, len(incidental_introns)):
                        intron_i_read_support = incidental_introns[i].get_read_support()
                        frac_i_read_support = intron_i_read_support / top_support
                        logger.debug(
                            "-island neighboring incidental intron[{}]={} has {} read support = {} frac of dominant".format(
                                i,
                                incidental_introns[i],
                                intron_i_read_support,
                                frac_i_read_support,
                            )
                        )
                        if frac_i_read_support < Splice_graph._min_alt_splice_freq:
                            # insufficient support, prune all introns with that or lower support.
                            for intron in incidental_introns[i:]:
                                if self._retain_alt_intron_on_read_support(
                                    intron, top_support
                                ):
                                    continue
                                logger.debug(
                                    "-pruning lowly supported intron: {}".format(intron)
                                )
                                introns_to_prune.add(intron)
                            break

                # periodic progress log per exon island visited
                _exon_islands_processed += 1
                if _progress_interval > 0:
                    _now = time.time()
                    if _now - _last_prog_t >= _progress_interval:
                        try:
                            logger.info(
                                f"[{self._contig_acc}{self._contig_strand}] [prune:low-support-introns] exon_islands_processed={_exon_islands_processed} introns_marked={len(introns_to_prune)} current_nodes={self._splice_graph.number_of_nodes()}"
                            )
                        except Exception:
                            pass
                        _last_prog_t = _now

        logger.info(
            f"[{self._contig_acc}{self._contig_strand}] -removing {len(introns_to_prune)} low supported introns in exon islands according to min alt splice freq."
        )

        self.purge_introns_from_splice_graph(introns_to_prune)

        return

    def write_intron_exon_splice_graph_bed_files(self, output_prefix, pad=0):

        exons_bed_file = "{}.exons.bed".format(output_prefix)
        introns_bed_file = "{}.introns.bed".format(output_prefix)

        exons_ofh = open(exons_bed_file, "a")
        introns_ofh = open(introns_bed_file, "a")

        exons_list = list()
        introns_list = list()

        for node in self._splice_graph:
            if type(node) == Exon:
                exons_list.append(node)
            elif type(node) == Intron:
                introns_list.append(node)
            else:
                # could be TSS or PolyA
                pass
                # raise RuntimeError("not intron or exon object... bug... ")

        exons_list = sorted(exons_list, key=lambda x: x._lend)
        introns_list = sorted(introns_list, key=lambda x: x._lend)

        for exon in exons_list:
            exons_ofh.write(exon.get_bed_row(pad=pad) + "\n")

        for intron in introns_list:
            introns_ofh.write(intron.get_bed_row(pad=pad) + "\n")

        exons_ofh.close()
        introns_ofh.close()

        return

    def describe_graph(self, outputfilename):

        if True:
            return  # disabling for now - files can be too big

        ofh = open(outputfilename, "a")

        nodes = list(self._splice_graph.nodes)

        nodes = sorted(nodes, key=lambda x: x._lend)

        for node in nodes:

            node_descr = self.describe_node(node)
            ofh.write(node_descr + "\n")

        ofh.close()

        return

    def describe_node(self, node):

        node_descr = ""
        preds = list(self._splice_graph.predecessors(node))
        if preds:
            pred_strs = list()
            for pred in preds:
                # print(pred)
                pred_strs.append(str(pred))
            node_descr += ">;<".join(pred_strs)
        else:
            node_descr += "."

        node_descr += "\t<" + str(node) + ">\t"

        succs = list(self._splice_graph.successors(node))
        if succs:
            succs_strs = list()
            for succ in succs:
                succs_strs.append(str(succ))
            node_descr += ">;<".join(succs_strs)
        else:
            node_descr += "."

        return node_descr

    def _merge_neighboring_proximal_unbranched_exon_segments(self):

        merged_node_ids = list()

        #
        #       \/                           \/
        # ------ ------ --------- -------------------
        #       /\                           /\
        #
        #       |~~~~~~~~~~~~~~~~~~~~~~~~~~~~|

        # start at a left-branched exon segment or no predecessors.

        # merge_segment_breaks_near_sites: a break between positions a and a+1 that
        # exists only as an input transcript boundary does not block the merge when it
        # lies within the alt-site window inward of a TSS / PolyA node now in the graph.
        # Inward: for a site on a model's left end (TSS on +, PolyA on -) the bases
        # P..P+W-1; for one on its right end (PolyA on +, TSS on -) the bases P-W..P-1.
        ignorable_break_starts = set()
        if LRAA_Globals.config.get("merge_segment_breaks_near_sites", False):
            strand = self._contig_strand
            for site_node in self._splice_graph.nodes:
                if type(site_node) == TSS:
                    W = LRAA_Globals.config["max_dist_between_alt_TSS_sites"]
                    left_end = strand == "+"
                elif type(site_node) == PolyAsite:
                    W = LRAA_Globals.config["max_dist_between_alt_polyA_sites"]
                    left_end = strand == "-"
                else:
                    continue
                P = site_node.get_coords()[0]
                if left_end:
                    ignorable_break_starts.update(range(P, P + W))
                else:
                    ignorable_break_starts.update(range(P - W, P))

        def input_boundary_break(a):
            # break between a and a+1 registered by an input transcript's ends
            if a in ignorable_break_starts:
                return False
            return (
                a in self._input_transcript_rend_boundaries
                or (a + 1) in self._input_transcript_lend_boundaries
            )

        ## identify all exon segments that are not preceded by exon segments
        def branched_left(node):
            assert type(node) == Exon

            lend, rend = node.get_coords()
            if input_boundary_break(lend - 1):
                return True

            if len(list(self._splice_graph.predecessors(node))) > 1:
                return True

            return False

        def branched_right(node):
            assert type(node) == Exon

            lend, rend = node.get_coords()

            if input_boundary_break(rend):
                return True

            if len(list(self._splice_graph.successors(node))) > 1:
                return True

            return False

        def branched_or_nothing_left(node):

            if branched_left(node):
                return True

            pred_nodes = list(self._splice_graph.predecessors(node))
            if len(pred_nodes) == 0:
                return True

            for pred_node in pred_nodes:

                if type(pred_node) == Exon:
                    if branched_right(pred_node):
                        return True

                else:
                    # non-exon pred
                    return True

            return False

        def branched_or_nothing_right(node):

            if branched_right(node):
                return True

            succ_nodes = list(self._splice_graph.successors(node))
            if len(succ_nodes) == 0:
                return True

            for succ_node in succ_nodes:

                if type(succ_node) == Exon:
                    if branched_left(succ_node):
                        return True

                else:
                    # non-exon pred
                    return True

            return False

        exon_segment_objs, intron_objs = self._get_exon_and_intron_nodes()

        init_exons = list()
        for exon_segment in exon_segment_objs:
            assert type(exon_segment) == Exon
            if branched_or_nothing_left(exon_segment) and not branched_or_nothing_right(
                exon_segment
            ):
                init_exons.append(exon_segment)

        def get_unbranched_exon_segments(init_node):
            exon_seg_list = [init_node]

            node = init_node
            while not branched_or_nothing_right(node):
                node = next(self._splice_graph.successors(node))
                assert type(node) == Exon
                exon_seg_list.append(node)

            return exon_seg_list

        progress_interval = (
            LRAA_Globals.config.get("log_splice_graph_merge_progress_interval_sec", 0)
            or 0
        )
        last_progress_t = time.time()
        total_init = len(init_exons)
        processed_init = 0

        for init_exon in init_exons:
            logger.debug(
                "Init exon candidate: {}".format(self.describe_node(init_exon))
            )
            assert type(init_exon) == Exon

            exons_to_merge_list = get_unbranched_exon_segments(init_exon)
            if len(exons_to_merge_list) < 2:
                continue

            # do merge (keep first exon, update attributes, then delete the others.
            exons_to_merge_list[0]._rend = exons_to_merge_list[-1]._rend
            exons_to_merge_list[0]._mean_coverage = self._get_mean_coverage(
                exons_to_merge_list[0]._lend, exons_to_merge_list[0]._rend
            )

            logger.debug(
                "Exons to merge: {}".format(
                    "\n".join(
                        [self.describe_node(exon) for exon in exons_to_merge_list]
                    )
                )
            )

            # direct first node to successors of last node.
            for succ_node in self._splice_graph.successors(exons_to_merge_list[-1]):
                self._splice_graph.add_edge(exons_to_merge_list[0], succ_node)

            # prune the intervening nodes.
            self._splice_graph.remove_nodes_from(exons_to_merge_list[1:])

            processed_init += 1
            if progress_interval > 0:
                now = time.time()
                if now - last_progress_t >= progress_interval:
                    try:
                        logger.info(
                            f"[{self._contig_acc}{self._contig_strand}] exon-merge progress: {processed_init}/{total_init} ({processed_init/max(total_init,1)*100:.2f}%) current_nodes={self._splice_graph.number_of_nodes()}"
                        )
                    except Exception:
                        pass
                    last_progress_t = now

        """
            
        for i in range(1, len(exon_segment_objs)):
            next_node = exon_segment_objs[i]

            if ( (not self._node_has_successors(prev_node))
                and
                (not self._node_has_predecessors(next_node))
                and next_node._lend - prev_node._rend - 1 < Splice_graph._inter_exon_segment_merge_dist):

                # merge next node into the prev node
                prev_node._rend = next_node._rend
                prev_node._mean_coverage = self._get_mean_coverage(prev_node._lend, prev_node._rend)

                for next_node_successor in self._splice_graph.successors(next_node):
                    self._splice_graph.add_edge(prev_node, next_node_successor)

                # remove next node
                merged_node_ids.append(next_node.get_id())
                self._splice_graph.remove_node(next_node)
            else:
                prev_node = next_node
                
        if LRAA_Globals.DEBUG:
            with open("__merged_exons.list", "a") as ofh:
                print("\n".join(merged_node_ids), file=ofh)

        """

    def _prune_exon_spurs_at_introns(self):

        logger.info(
            f"[{self._contig_acc}{self._contig_strand}] checking for exon spurs at introns"
        )

        exon_segment_objs, intron_objs = self._get_exon_and_intron_nodes()

        #######           ---------------------
        #                /       ^intron^      \
        #    -----------/===                 ===\-------------------
        #                R_spur              L_spur

        ## //TODO: incorporate read coverage checks

        def is_R_spur(exon_node):

            logger.debug("Evaluating {} as potential R_spur".format(exon_node))

            has_successor = self._node_has_successors(exon_node)

            has_intron_predecessor = False
            has_alt_intron = False

            for predecessor in self._splice_graph.predecessors(exon_node):
                if type(predecessor) == Intron:
                    has_intron_predecessor = True

                elif type(predecessor) == Exon:
                    for successor in self._splice_graph.successors(predecessor):
                        if type(successor) == Intron:
                            has_alt_intron = True

            # return (not has_intron_successor) and (not has_intron_predecessor) and has_alt_intron
            R_spur_boolean = (
                (not has_successor) and (not has_intron_predecessor) and has_alt_intron
            )

            logger.debug(
                "{} is R spur == {}, (not has_successor = {}), (not has_intron_predecessor = {}), and (has_alt_intron = {})".format(
                    exon_node,
                    R_spur_boolean,
                    not has_successor,
                    not has_intron_predecessor,
                    has_alt_intron,
                )
            )

            return R_spur_boolean

        #######           ---------------------
        #                /       ^intron^      \
        #    -----------/===                 ===\-------------------
        #                R_spur              L_spur

        def is_L_spur(exon_node):

            logger.debug("Evaluating {} as potential L_spur".format(exon_node))

            has_predecessor = self._node_has_predecessors(exon_node)

            if has_predecessor:
                logger.debug(
                    "{} has predecessors: {}".format(
                        exon_node, list(self._splice_graph.predecessors(exon_node))
                    )
                )

            has_intron_successor = False
            has_alt_intron = False

            for successor in self._splice_graph.successors(exon_node):
                if type(successor) == Intron:
                    has_intron_successor = True

                elif type(successor) == Exon:
                    for predecessor in self._splice_graph.predecessors(successor):
                        logger.debug(
                            "evaluating if predecessor {} of successor {} to {} is an intron".format(
                                predecessor, successor, exon_node
                            )
                        )
                        if type(predecessor) == Intron:
                            has_alt_intron = True

            L_spur_boolean = (
                (not has_predecessor) and (not has_intron_successor) and has_alt_intron
            )

            logger.debug(
                "{} is L spur == {}, (not has_predecessor = {}), (not has_intron_successor = {}), and (has_alt_intron = {})".format(
                    exon_node,
                    L_spur_boolean,
                    not has_predecessor,
                    not has_intron_successor,
                    has_alt_intron,
                )
            )

            return L_spur_boolean

        max_spur_length = LRAA_Globals.config["max_exon_spur_length"]
        exons_to_prune = list()

        for exon in exon_segment_objs:
            if exon.get_feature_length() > max_spur_length:
                logger.debug(
                    "Retaining %s because feature length %d exceeds max_exon_spur_length %d",
                    exon,
                    exon.get_feature_length(),
                    max_spur_length,
                )
                continue

            if is_L_spur(exon) or is_R_spur(exon):
                exons_to_prune.append(exon)

        # no pruning if overlaps an input reference transcript
        if len(exons_to_prune) > 0:
            exons_no_overlap_with_ref = list()
            num_retained = 0
            for exon in exons_to_prune:
                exon_lend, exon_rend = exon.get_coords()
                if (
                    len(
                        self._input_transcript_exon_coords_itree[
                            exon_lend : exon_rend + 1
                        ]
                    )
                    == 0
                ):
                    exons_no_overlap_with_ref.append(exon)
                else:
                    num_retained += 1
                    logger.debug(
                        f"-retaining exon spur {exon} {exon_lend}-{exon_rend} due to overlap with ref transcript exon"
                    )

            logger.info(
                f"[{self._contig_acc}{self._contig_strand}] -retaining {num_retained} exon spurs due to overlap with input transcripts"
            )
            exons_to_prune = exons_no_overlap_with_ref

        if exons_to_prune:
            logger.info(
                f"[{self._contig_acc}{self._contig_strand}] -removing {len(exons_to_prune)} exon spurs"
            )

            if LRAA_Globals.DEBUG:
                with open("__pruned_exon_spurs.list", "a") as ofh:
                    for exon in exons_to_prune:
                        print(exon.get_id(), file=ofh)

            self._splice_graph.remove_nodes_from(exons_to_prune)
        else:
            logger.debug("-no spurs to prune.")

        return

    def _finalize_splice_graph(self):
        """Populate interval trees and node indexes.
        Adds progress logging and bulk IntervalTree construction to mitigate long silent periods on very large graphs.
        """

        t0 = time.time()
        progress_interval = (
            LRAA_Globals.config.get("finalize_splice_graph_progress_interval_sec", 0)
            or 0
        )
        progress_every_n = (
            LRAA_Globals.config.get("finalize_splice_graph_progress_every_n", 0) or 0
        )

        def _rss_mb():
            try:
                import psutil  # type: ignore

                return psutil.Process(os.getpid()).memory_info().rss / (1024.0 * 1024.0)
            except Exception:
                return None

        self._node_id_to_node.clear()
        nodes = list(self._splice_graph)
        total_nodes = len(nodes)
        last_log_t = t0
        intervals = []
        exon_ct = 0
        tss_ct = 0
        polyA_ct = 0

        # build intervals list (bulk construction faster than repeated assignment)
        for idx, node in enumerate(nodes):
            self._node_id_to_node[node.get_id()] = node
            if type(node) == Exon:
                lend, rend = node.get_coords()
                intervals.append(itree.Interval(lend, rend + 1, node))
                exon_ct += 1
            elif type(node) == TSS:
                TSS_coord, _ = node.get_coords()
                half_dist = int(
                    LRAA_Globals.config["max_dist_between_alt_TSS_sites"] / 2
                )
                intervals.append(
                    itree.Interval(
                        TSS_coord - half_dist, TSS_coord + half_dist + 1, node
                    )
                )
                tss_ct += 1
            elif type(node) == PolyAsite:
                polyA_coord, _ = node.get_coords()
                half_dist = int(
                    LRAA_Globals.config["max_dist_between_alt_polyA_sites"] / 2
                )
                intervals.append(
                    itree.Interval(
                        polyA_coord - half_dist, polyA_coord + half_dist + 1, node
                    )
                )
                polyA_ct += 1

            # progress logging conditions
            if total_nodes > 0 and (
                (progress_every_n > 0 and (idx + 1) % progress_every_n == 0)
                or (
                    progress_interval > 0
                    and time.time() - last_log_t >= progress_interval
                )
            ):
                try:
                    rss = _rss_mb()
                    rss_txt = f" rss={rss:.1f}MB" if rss is not None else ""
                    logger.info(
                        f"[{self._contig_acc}{self._contig_strand}] [finalize-sg] nodes_processed={idx+1}/{total_nodes} exons={exon_ct} TSS={tss_ct} PolyA={polyA_ct}{rss_txt}"
                    )
                except Exception:
                    pass
                last_log_t = time.time()

        # Bulk create exon/TSS/PolyA interval tree
        self._itree_exon_segments = itree.IntervalTree(intervals)

        self._validate_itree()

        # intron interval tree
        intron_t0 = time.time()
        intron_intervals = []
        for intron_obj in self._intron_objs.values():
            lend, rend = intron_obj.get_coords()
            intron_intervals.append(itree.Interval(lend, rend + 1, intron_obj))
        self._itree_introns = itree.IntervalTree(intron_intervals)
        intron_dt = time.time() - intron_t0

        dt = time.time() - t0
        try:
            logger.info(
                f"[{self._contig_acc}{self._contig_strand}] finalize splice-graph complete: nodes={total_nodes} exons={exon_ct} TSS={tss_ct} PolyA={polyA_ct} introns={len(intron_intervals)} elapsed={dt:.2f}s intron_tree={intron_dt:.2f}s"
            )
        except Exception:
            pass

        return

    def _discover_connected_components_with_progress(
        self, contig_acc, contig_strand, stage_label="initial"
    ):
        """Discover connected components with optional progress logging.
        For very large graphs networkx.connected_components can take time; we stream nodes and periodically log counts.
        """
        do_timing = LRAA_Globals.config.get("log_splice_graph_component_timing", True)
        interval_sec = (
            LRAA_Globals.config.get("cc_discovery_progress_interval_sec", 0) or 0
        )
        every_n = LRAA_Globals.config.get("cc_discovery_progress_every_n", 0) or 0
        t0 = time.time() if do_timing else None
        if do_timing:
            logger.info(
                f"[{contig_acc}{contig_strand}] discovering connected components ({stage_label}) ..."
            )

        # We fall back to standard networkx call; emulate progress by iterating after converting to undirected.
        G_u = self._splice_graph.to_undirected()
        # networkx.connected_components returns a generator; we iterate and log.
        components = []
        last_log_t = time.time()
        processed_nodes = 0
        total_nodes = G_u.number_of_nodes()

        for comp in nx.connected_components(G_u):
            components.append(comp)
            processed_nodes += len(comp)
            now = time.time()
            if (
                every_n > 0 and processed_nodes >= len(components) * every_n
            ) or (  # simplistic threshold
                interval_sec > 0 and now - last_log_t >= interval_sec
            ):
                try:
                    frac = processed_nodes / max(total_nodes, 1)
                    logger.info(
                        f"[{contig_acc}{contig_strand}] [cc:{stage_label}] components={len(components)} nodes_accounted={processed_nodes}/{total_nodes} ({frac*100:.2f}%)"
                    )
                except Exception:
                    pass
                last_log_t = now

        if do_timing:
            dt = time.time() - t0
            logger.info(
                f"[{contig_acc}{contig_strand}] connected components ({stage_label}) discovered: {len(components)} (elapsed {dt:.2f}s)"
            )

        return components

    def _assign_nodes_to_components_with_progress(self, contig_acc, contig_strand):
        interval_sec = (
            LRAA_Globals.config.get("component_assign_progress_interval_sec", 0) or 0
        )
        every_n = LRAA_Globals.config.get("component_assign_progress_every_n", 0) or 0
        total_components = len(self._components)
        total_nodes = sum(len(c) for c in self._components)
        processed_nodes = 0
        last_log_t = time.time()
        self._node_id_to_component.clear()
        for i, component in enumerate(self._components):
            for node in component:
                self._node_id_to_component[node.get_id()] = i
                processed_nodes += 1
                now = time.time()
                if (every_n > 0 and processed_nodes % every_n == 0) or (
                    interval_sec > 0 and now - last_log_t >= interval_sec
                ):
                    try:
                        frac = processed_nodes / max(total_nodes, 1)
                        logger.info(
                            f"[{contig_acc}{contig_strand}] [component-assign] components_done={i+1}/{total_components} nodes_assigned={processed_nodes}/{total_nodes} ({frac*100:.2f}%)"
                        )
                    except Exception:
                        pass
                    last_log_t = now
        try:
            logger.info(
                f"[{contig_acc}{contig_strand}] component assignment complete: components={total_components} nodes={total_nodes}"
            )
        except Exception:
            pass
        return

    def _validate_itree(self):

        itree = self._itree_exon_segments

        if LRAA_Globals.DEBUG:
            with open("__itree_contents.txt", "wt") as ofh:
                for interval in itree:
                    print(str(interval), file=ofh)

        for node in self._splice_graph:
            if type(node) != Intron:
                # ensure we find it when querying the itree
                lend, rend = node.get_coords()

                overlapping_intervals = itree[lend : rend + 1]
                overlapping_interval_nodes = [i.data for i in overlapping_intervals]
                if node not in overlapping_interval_nodes:
                    raise RuntimeError(
                        "Error, node {} not found among overlapping intervals in itree: {}".format(
                            node, overlapping_intervals
                        )
                    )

        logger.info(f"[{self._contig_acc}{self._contig_strand}] itree validates.")

    def _is_unspliced_exon_segment_artifact(self, exon, intron):

        # ensure not overlapping with a reference exon
        exon_lend, exon_rend = exon.get_coords()
        if (
            self._input_transcript_exon_coords_itree[exon_lend : exon_rend + 1]
            is not None
        ):
            # must retain it if it overlaps with a ref exon segment
            return False

        if (
            exon.get_read_support()
            < Splice_graph._min_alt_unspliced_freq * intron.get_read_support()
        ):
            return True

        intron_lend, intron_rend = intron.get_coords()

        # prune singleton exon segments falling in sufficiently expressed introns:
        if (not self._node_has_predecessors(exon)) and (
            not self._node_has_successors(exon)
        ):
            return True

        return False

    def _prune_unspliced_introns(self):

        draft_splice_graph = self._splice_graph

        intron_objs = list()
        exon_segment_objs = list()

        for node in draft_splice_graph:
            if type(node) == Intron:
                intron_objs.append(node)
            elif type(node) == Exon:
                exon_segment_objs.append(node)
            else:
                raise RuntimeError(
                    "Error, not identifying node: {} as Exon or Intron type - instead {} ".format(
                        node, type(node)
                    )
                )

        # build interval tree for exon segments.

        exon_itree = itree.IntervalTree()
        for exon_seg in exon_segment_objs:
            exon_lend, exon_rend = exon_seg.get_coords()
            exon_itree[exon_lend : exon_rend + 1] = exon_seg

        exons_to_purge = set()

        ## should we restrict to certain introns here? min coverage? YES!!!

        # progress logging controls
        _progress_interval = float(
            LRAA_Globals.config.get("prune_unspliced_exons_progress_interval_sec", 0)
            or 0
        )
        _last_prog_t = time.time()
        _total_introns = len(intron_objs)
        _processed_introns = 0

        for intron in intron_objs:
            intron_lend, intron_rend = intron.get_coords()
            overlapping_exon_segs = exon_itree[intron_lend : intron_rend + 1]

            for overlapping_exon_seg in overlapping_exon_segs:
                exon_seg = overlapping_exon_seg.data
                if self._is_unspliced_exon_segment_artifact(
                    exon=exon_seg, intron=intron
                ):
                    exons_to_purge.add(exon_seg)

            # periodic progress log
            _processed_introns += 1
            if _progress_interval > 0:
                _now = time.time()
                if _now - _last_prog_t >= _progress_interval:
                    try:
                        frac = _processed_introns / max(_total_introns, 1)
                        logger.info(
                            f"[{self._contig_acc}{self._contig_strand}] [prune:unspliced] introns {_processed_introns}/{_total_introns} ({frac*100:.2f}%) exons_marked={len(exons_to_purge)}"
                        )
                    except Exception:
                        pass
                    _last_prog_t = _now

        logger.info(
            "-removing {} likely unspliced exon segments based on intron overlap".format(
                len(exons_to_purge)
            )
        )
        if exons_to_purge:
            draft_splice_graph.remove_nodes_from(exons_to_purge)

        if LRAA_Globals.DEBUG:
            exons_to_purge = list(exons_to_purge)
            exons_to_purge = sorted(exons_to_purge, key=lambda x: x._lend)
            with open(
                "__exon_segments_to_purge.bed", "a"
            ) as ofh:  # file should be already created based on earlier low expressed exon segments overlapping introns removal step
                for exon in exons_to_purge:
                    ofh.write(exon.get_bed_row(pad=1) + "\n")

        return

    def is_empty(self):
        return len(self._splice_graph) == 0

    def _eliminate_low_support_TSS(self, node_list):

        logger.info(
            f"[{self._contig_acc}{self._contig_strand}] pruning low support TSS ..."
        )

        TSS_list = list()

        for node in node_list:
            if type(node) == TSS:
                TSS_list.append(node)

        cap_active = LRAA_Globals.config.get(
            "prune_uncapped_alt_TSS", False
        ) and getattr(self, "_TSS_cap_active", False)

        if TSS_list and cap_active:
            # before the support-fraction purge: in truncation-heavy cells the capped
            # upstream site can fall below min_TSS_iso_fraction only because its
            # truncated reads pile up downstream
            TSS_list = self._prune_uncapped_alt_TSS(TSS_list)

        if TSS_list:

            sum_TSS_read_support = 0
            for TSS_obj in TSS_list:
                sum_TSS_read_support += TSS_obj.get_read_support()

            min_TSS_iso_fraction = LRAA_Globals.config["min_TSS_iso_fraction"]

            TSS_to_purge = list()

            TSS_list = sorted(
                TSS_list, key=lambda x: x.get_read_support(), reverse=True
            )

            # progress controls
            prog_interval = float(
                LRAA_Globals.config.get("tss_prune_progress_interval_sec", 0) or 0
            )
            prog_every_n = int(
                LRAA_Globals.config.get("tss_prune_progress_every_n", 0) or 0
            )
            last_log_t = time.time()

            for i, TSS_obj in enumerate(TSS_list):
                frac_read_support = TSS_obj.get_read_support() / sum_TSS_read_support
                if frac_read_support < min_TSS_iso_fraction:
                    TSS_to_purge = TSS_list[i:]
                    TSS_list = TSS_list[0:i]
                    break
                # periodic progress while scanning support-ordered TSS list
                if (prog_every_n > 0 and (i + 1) % prog_every_n == 0) or (
                    prog_interval > 0 and time.time() - last_log_t >= prog_interval
                ):
                    try:
                        logger.info(
                            f"[{self._contig_acc}{self._contig_strand}] [tss-prune] scanned={i+1}/{len(TSS_list)}"
                        )
                    except Exception:
                        pass
                    last_log_t = time.time()

            if TSS_to_purge:
                TSS_to_purge = self._keep_cluster_supported_sites(
                    TSS_to_purge,
                    TSS_list + TSS_to_purge,
                    min_TSS_iso_fraction,
                    LRAA_Globals.config["min_alignments_define_TSS_site"],
                    require_cap=True,
                    cap_active=cap_active,
                )

            if TSS_to_purge:
                logger.debug(
                    "Purging TSSs due to min isoform fraction requirements: {}".format(
                        TSS_to_purge
                    )
                )
                for TSS_obj in TSS_to_purge:
                    self._TSS_objs.remove(TSS_obj)
                self._splice_graph.remove_nodes_from(TSS_to_purge)
                TSS_to_purge.clear()

            # remove remaining potential degradation products
            # walk the splice graph along linear exon connections and prune alt TSSs that have lower than the frac dominant support
            TSS_to_purge = set()  # reinit as set
            max_frac_TSS_is_degradation = LRAA_Globals.config[
                "max_frac_alt_TSS_from_degradation"
            ]  # if neighboring TSS has this frac or less, gets purged as degradation product
            scanned = 0
            for TSS_obj in TSS_list:
                if TSS_obj in TSS_to_purge:
                    continue

                logger.debug(
                    "Evaluationg TSS for purge as degradation TSS: {}".format(TSS_obj)
                )

                # check if not connected
                if (
                    len(list(self._splice_graph.successors(TSS_obj))) == 0
                    and len(list(self._splice_graph.predecessors(TSS_obj))) == 0
                ):
                    TSS_to_purge.add(TSS_obj)
                    logger.warning(
                        "TSS_obj wasnt connected in the graph... removing it. {}".format(
                            TSS_obj
                        )
                    )
                    continue

                this_TSS_support = TSS_obj.get_read_support()

                connected_exons = (
                    self._splice_graph.successors(TSS_obj)
                    if self._contig_strand == "+"
                    else self._splice_graph.predecessors(TSS_obj)
                )
                connected_exons = [x for x in connected_exons if type(x) == Exon]

                assert (
                    len(connected_exons) == 1
                ), "Error, TSS_obj is not connected to a single exon: {}, connected_exons: {} ".format(
                    TSS_obj, connected_exons
                )
                connected_exon = connected_exons[0]
                have_connected = True
                while have_connected:
                    # periodic progress during degradation walk
                    scanned += 1
                    if (prog_every_n > 0 and scanned % prog_every_n == 0) or (
                        prog_interval > 0 and time.time() - last_log_t >= prog_interval
                    ):
                        try:
                            logger.info(
                                f"[{self._contig_acc}{self._contig_strand}] [tss-degradation] traversals={scanned} current_exon={connected_exon}"
                            )
                        except Exception:
                            pass
                        last_log_t = time.time()
                    have_connected = False
                    connected_exons = (
                        self._splice_graph.successors(connected_exon)
                        if self._contig_strand == "+"
                        else self._splice_graph.predecessors(connected_exon)
                    )
                    connected_exons = [x for x in connected_exons if type(x) == Exon]
                    if len(connected_exons) == 1:
                        have_connected = True
                        connected_exon = connected_exons[0]
                        # examine potential alt TSS candidate
                        alt_TSS_candidates = (
                            self._splice_graph.predecessors(connected_exon)
                            if self._contig_strand == "+"
                            else self._splice_graph.successors(connected_exon)
                        )
                        alt_TSS_candidates = [
                            x for x in alt_TSS_candidates if type(x) == TSS
                        ]
                        if len(alt_TSS_candidates) == 1:
                            alt_TSS_candidate = alt_TSS_candidates[0]
                            if (
                                alt_TSS_candidate not in TSS_to_purge
                                and not (
                                    cap_active
                                    and self._TSS_is_capped(alt_TSS_candidate)
                                    and LRAA_Globals.config.get(
                                        "protect_capped_alt_TSS", True
                                    )
                                )
                                and alt_TSS_candidate.get_read_support()
                                / this_TSS_support
                                <= max_frac_TSS_is_degradation
                            ):
                                TSS_to_purge.add(alt_TSS_candidate)
                                logger.debug(
                                    "-purging degradation TSS: {}".format(
                                        alt_TSS_candidate
                                    )
                                )

            if TSS_to_purge:
                logger.debug(
                    "Purging TSSs due to max frac degradation requirements: {}".format(
                        TSS_to_purge
                    )
                )
                for TSS_obj in TSS_to_purge:
                    self._TSS_objs.remove(TSS_obj)
                self._splice_graph.remove_nodes_from(TSS_to_purge)

        return

    def _TSS_cap_frac(self, TSS_obj):
        return TSS_obj.get_cap_frac(
            LRAA_Globals.config["min_TSS_cap_informative_reads"]
        )

    def _TSS_is_capped(self, TSS_obj):
        frac = self._TSS_cap_frac(TSS_obj)
        return frac is not None and frac >= LRAA_Globals.config["min_TSS_cap_frac"]

    def _TSS_is_uncapped(self, TSS_obj):
        frac = self._TSS_cap_frac(TSS_obj)
        return frac is not None and frac < LRAA_Globals.config["min_TSS_cap_frac"]

    def _TSS_reachable_downstream(self, source_TSS_objs):
        """TSSs whose first exon segment lies 3' of a source TSS along any splice
        graph path (exons and introns), sources excluded."""
        succ = (
            self._splice_graph.successors
            if self._contig_strand == "+"
            else self._splice_graph.predecessors
        )
        pred = (
            self._splice_graph.predecessors
            if self._contig_strand == "+"
            else self._splice_graph.successors
        )
        seen = set()
        frontier = [
            x for t in source_TSS_objs for x in succ(t) if type(x) in (Exon, Intron)
        ]
        reached = set()
        while frontier:
            node = frontier.pop()
            if node in seen:
                continue
            seen.add(node)
            for x in pred(node):
                if type(x) == TSS:
                    reached.add(x)
            frontier.extend(x for x in succ(node) if type(x) in (Exon, Intron))
        return reached - set(source_TSS_objs)

    def _prune_uncapped_alt_TSS(self, TSS_list):
        """Remove TSSs downstream of a capped site whose own reads are rarely capped
        (5' truncation products). See prune_uncapped_alt_TSS."""
        capped = [t for t in TSS_list if self._TSS_is_capped(t)]
        if not capped:
            return TSS_list
        to_purge = {
            t
            for t in self._TSS_reachable_downstream(capped)
            if t in TSS_list and self._TSS_is_uncapped(t)
        }
        if to_purge:
            logger.info(
                "[{}{}] pruned {} uncapped alt TSS downstream of capped sites".format(
                    self._contig_acc, self._contig_strand, len(to_purge)
                )
            )
            for TSS_obj in to_purge:
                logger.debug("-purging uncapped alt TSS {}".format(TSS_obj))
                self._TSS_objs.remove(TSS_obj)
            self._splice_graph.remove_nodes_from(to_purge)
        return [t for t in TSS_list if t not in to_purge]

    def _resolve_PAS_provisional_PolyA(self, PolyA_list):
        """Keep a PAS-spared A-rich PolyA site only as its component's dominant 3' end.

        _incorporate_PolyA_objects keeps a read-derived site that looks internally
        primed when a PAS hexamer sits upstream, but only provisionally. Here, with the
        component (gene) known, such a site stays if it has the most read support of
        any PolyA site in the component AND at least
        polyA_IP_veto_spare_PAS_min_dominance times the support of the best site that
        was not spared this way (with no such site, being the top site suffices).
        Otherwise the veto applies after all: the node and its _PolyA_objs entry go.

        Returns the PolyA sites that remain.
        """

        provisional = [x for x in PolyA_list if x.is_pas_provisional()]
        if not provisional:
            return PolyA_list

        top_support = max(x.get_read_support() for x in PolyA_list)
        other_support = [
            x.get_read_support() for x in PolyA_list if not x.is_pas_provisional()
        ]
        best_other = max(other_support) if other_support else 0
        # The SE graph's components are patches of unspliced coverage, not genes: there the
        # site must dominate the polyA sites of the spliced isoforms over it as well.
        against_spliced = (
            self._restrict_splice_type == "SE"
            and SEGraphRules.active()
            and LRAA_Globals.config.get("SE_graph_primed_polyA_vs_spliced_sites", False)
        )
        min_dominance = (
            LRAA_Globals.config.get("polyA_IP_veto_spare_PAS_min_dominance", 0) or 0
        )

        to_purge = list()
        for polyA_obj in provisional:
            support = polyA_obj.get_read_support()
            others = best_other
            if against_spliced:
                others = max(
                    others,
                    SEGraphRules.best_spliced_polyA_support(self, polyA_obj.get_coords()[0]),
                )
            if support >= top_support and support >= min_dominance * others:
                continue
            to_purge.append(polyA_obj)

        if to_purge:
            logger.debug(
                "Purging PAS-spared A-rich PolyA sites that are not their component's "
                "dominant 3' end: {}".format(to_purge)
            )
            for polyA_obj in to_purge:
                self._PolyA_objs.remove(polyA_obj)
            self._splice_graph.remove_nodes_from(to_purge)

        return [x for x in PolyA_list if x not in to_purge]

    def _keep_cluster_supported_sites(
        self, to_purge, all_sites, min_frac, min_reads, require_cap, cap_active=False
    ):
        """Cell-type aware pruning (site_cell_clusters_tsv): of the sites failing the
        pooled support fraction, keep those passing it within some cell cluster's reads
        (SiteClusters.kept_by_clusters); a TSS must also carry the cap signature.
        Returns the sites still to purge; a kept site records its clusters in
        .cluster_kept."""
        if not any(getattr(x, "cluster_support", None) for x in to_purge):
            return to_purge
        if require_cap and not cap_active:
            return to_purge
        # Exact reads and cells per cluster from the full bam (SiteClusters.count_exact),
        # for the component's sites, when some failing site could reach min_reads in a
        # cluster (its weighted cluster count estimates the true one).
        # With a full bam the test is made only on exact counts. The full-bam lookup is
        # skipped when no failing site comes near min_reads in any cluster: its weighted
        # cluster count estimates the exact one (with sampling noise where the reads
        # were thinned, hence the margin).
        if SiteClusters.get_full_bam():
            if not any(
                max((getattr(x, "cluster_support", None) or {0: 0}).values())
                >= 0.5 * min_reads
                for x in to_purge
            ):
                return to_purge
            SiteClusters.count_exact(self, all_sites, "TSS" if require_cap else "PolyA")
        max_down_A = LRAA_Globals.config.get("site_cell_clusters_PolyA_max_downstream_A")
        still_purge = list()
        n_kept = 0
        eval_log = LRAA_Globals.config.get("site_cell_clusters_eval_log", False)
        for site in to_purge:
            clusters = SiteClusters.kept_by_clusters(site, all_sites, min_frac, min_reads)
            down_A = None
            if not require_cap:
                down_A = Util_funcs.downstream_A_count(
                    self._contig_seq_str, site.get_coords()[0], self._contig_strand
                )
            if eval_log:
                self._log_site_cluster_eval(site, all_sites, clusters, require_cap, down_A)
            if clusters and down_A is not None and max_down_A is not None and down_A > max_down_A:
                # an A-rich genomic 3' flank: the oligo-dT primer had a template, so a
                # site kept only by a cluster is too likely internally primed
                clusters = []
            if clusters and (not require_cap or self._TSS_is_capped(site)):
                site.cluster_kept = clusters
                n_kept += 1
                logger.debug(
                    "-keeping {} by cell cluster(s) {}".format(site, ",".join(clusters))
                )
            else:
                still_purge.append(site)
        if n_kept:
            logger.info(
                "[{}{}] kept {} {} site(s) supported within a cell cluster".format(
                    self._contig_acc,
                    self._contig_strand,
                    n_kept,
                    "TSS" if require_cap else "PolyA",
                )
            )
        return still_purge

    def _log_site_cluster_eval(self, site, all_sites, clusters, is_TSS, down_A=None):
        """One SITE_CLUSTER_EVAL line per candidate (config site_cell_clusters_eval_log):
        kind, contig, strand, position, pooled reads / pooled total, cap fraction,
        passing clusters, every cluster's reads/total/best other site's reads, and the
        component (its first site position), then each cluster's raw reads/total --
        for tuning the rule."""
        pooled_tot = sum(s.get_read_support() for s in all_sites)
        tots = defaultdict(float)
        for s in all_sites:
            for c, n in (getattr(s, "cluster_support", None) or {}).items():
                tots[c] += n
        own = getattr(site, "cluster_support", None) or {}
        best_other = defaultdict(float)
        for s in all_sites:
            if s is site:
                continue
            for c, n in (getattr(s, "cluster_support", None) or {}).items():
                best_other[c] = max(best_other[c], n)
        own_reads = getattr(site, "cluster_reads", None) or {}
        tot_reads = defaultdict(float)
        for s in all_sites:
            for c, n in (getattr(s, "cluster_reads", None) or {}).items():
                tot_reads[c] += n
        # exact full-bam counts (SiteClusters.count_exact), when made: site reads /
        # component reads / site cells per cluster; NA otherwise
        own_exact = getattr(site, "cluster_exact", None) or {}
        have_exact = getattr(site, "cluster_exact", None) is not None
        tot_exact = defaultdict(int)
        for s in all_sites:
            for c, (n, _) in (getattr(s, "cluster_exact", None) or {}).items():
                tot_exact[c] += n

        def exact_fields(c):
            if not have_exact:
                return ("NA", "NA", "NA")
            n, cells = own_exact.get(c, (0, 0))
            return (n, tot_exact[c], cells)

        cap = self._TSS_cap_frac(site) if is_TSS else None
        component = min(s.get_coords()[0] for s in all_sites)
        logger.info(
            "SITE_CLUSTER_EVAL\t{}\t{}\t{}\t{}\t{:.2f}\t{:.2f}\t{}\t{}\t{}\t{}\t{}".format(
                "TSS" if is_TSS else "PolyA",
                self._contig_acc,
                self._contig_strand,
                site.get_coords()[0],
                site.get_read_support(),
                pooled_tot,
                "NA" if cap is None else "{:.3f}".format(cap),
                ",".join(clusters) if clusters else "-",
                ";".join(
                    "{}:{:.2f}/{:.2f}/{:.2f}/{:.0f}/{:.0f}/{}/{}/{}".format(
                        c, own.get(c, 0.0), tots[c], best_other[c], own_reads.get(c, 0), tot_reads[c],
                        *exact_fields(c)
                    )
                    for c in sorted(set(tots) | set(own_exact))
                ),
                component,
                "NA" if down_A is None else down_A,
            )
        )

    def _eliminate_low_support_PolyA(self, node_list):
        logger.info(
            f"[{self._contig_acc}{self._contig_strand}] pruning low support PolyA ..."
        )

        PolyA_list = list()
        for node in node_list:
            if type(node) == PolyAsite:
                PolyA_list.append(node)

        PolyA_list = self._resolve_PAS_provisional_PolyA(PolyA_list)

        if PolyA_list:
            sum_PolyA_read_support = 0
            for PolyA_obj in PolyA_list:
                sum_PolyA_read_support += PolyA_obj.get_read_support()

            min_PolyA_iso_fraction = LRAA_Globals.config["min_PolyA_iso_fraction"]
            PolyA_to_purge = list()

            PolyA_list = sorted(
                PolyA_list, key=lambda x: x.get_read_support(), reverse=True
            )

            prog_interval = float(
                LRAA_Globals.config.get("polya_prune_progress_interval_sec", 0) or 0
            )
            prog_every_n = int(
                LRAA_Globals.config.get("polya_prune_progress_every_n", 0) or 0
            )
            last_log_t = time.time()

            for i, PolyA_obj in enumerate(PolyA_list):
                frac_read_support = (
                    PolyA_obj.get_read_support() / sum_PolyA_read_support
                )
                if frac_read_support < min_PolyA_iso_fraction:
                    PolyA_to_purge = PolyA_list[i:]
                    PolyA_list = PolyA_list[0:i]
                    break
                if (prog_every_n > 0 and (i + 1) % prog_every_n == 0) or (
                    prog_interval > 0 and time.time() - last_log_t >= prog_interval
                ):
                    try:
                        logger.info(
                            f"[{self._contig_acc}{self._contig_strand}] [polya-prune] scanned={i+1}/{len(PolyA_list)}"
                        )
                    except Exception:
                        pass
                    last_log_t = time.time()

            weak = SEGraphRules.weak_polyA_sites(self, PolyA_list)
            if weak:
                PolyA_list = [x for x in PolyA_list if x not in weak]
                PolyA_to_purge = list(PolyA_to_purge) + weak

            if PolyA_to_purge and LRAA_Globals.config.get(
                "site_cell_clusters_rescue_PolyA", False
            ):
                PolyA_to_purge = self._keep_cluster_supported_sites(
                    PolyA_to_purge,
                    PolyA_list + PolyA_to_purge,
                    min_PolyA_iso_fraction,
                    LRAA_Globals.config["min_alignments_define_polyA_site"],
                    require_cap=False,
                )

            if PolyA_to_purge:
                logger.debug(
                    "Purging PolyAs due to min isoform fraction requirements: {}".format(
                        PolyA_to_purge
                    )
                )
                for PolyA_obj in PolyA_to_purge:
                    self._PolyA_objs.remove(PolyA_obj)
                self._splice_graph.remove_nodes_from(PolyA_to_purge)

        return

    def reset_exon_coverage_via_pretty_alignments(self, pretty_alignments):
        self._initialize_contig_coverage()

        # recompute base coverage with optional progress reporting
        total = (
            len(pretty_alignments) if hasattr(pretty_alignments, "__len__") else None
        )
        show_progress = LRAA_Globals.config.get("show_progress_cov_reset", True)
        prefer_tqdm = LRAA_Globals.config.get("use_tqdm_progress", True)
        update_every_n = LRAA_Globals.config.get("cov_reset_update_every_n", 5000)
        update_interval = LRAA_Globals.config.get("cov_reset_update_interval_sec", 2.0)

        pbar = None
        if show_progress and prefer_tqdm and total:
            try:
                import importlib

                _mod = importlib.import_module("tqdm")
                _tqdm = getattr(_mod, "tqdm", None)
                if _tqdm is not None:
                    desc = f"cov-reset [{self._contig_acc}{self._contig_strand}]"
                    pbar = _tqdm(
                        total=total,
                        desc=desc,
                        unit="reads",
                        leave=False,
                        dynamic_ncols=True,
                    )
            except Exception:
                pbar = None

        import time as _time
        import sys as _sys

        last_update_t = _time.time()
        processed = 0

        # recompute base coverage
        for idx, pretty_alignment in enumerate(pretty_alignments):
            for pretty_segment in pretty_alignment.get_pretty_alignment_segments():
                lend, rend = pretty_segment
                for i in range(lend, rend + 1):
                    if i < self._contig_seq_len:
                        self._contig_base_cov[i] += 1
                    else:
                        break
            processed += 1
            if pbar is not None:
                try:
                    pbar.update(1)
                except Exception:
                    pbar = None
            elif show_progress and total:
                do_emit = False
                if (
                    update_every_n
                    and update_every_n > 0
                    and (processed % update_every_n == 0)
                ):
                    do_emit = True
                now = _time.time()
                if (
                    update_interval
                    and update_interval > 0
                    and (now - last_update_t) >= update_interval
                ):
                    do_emit = True
                if do_emit:
                    frac = (processed / total) * 100.0
                    # simple stderr progress line
                    _sys.stderr.write(
                        f"\r[{self._contig_acc}{self._contig_strand}] cov-reset: {processed}/{total} ({frac:.2f}%)    "
                    )
                    _sys.stderr.flush()
                    last_update_t = now

        if pbar is not None:
            try:
                pbar.close()
            except Exception:
                pass
        elif show_progress and total:
            try:
                _sys.stderr.write("\n")
                _sys.stderr.flush()
            except Exception:
                pass

        # reassign exon coverage values.
        exon_segment_objs, intron_objs = self._get_exon_and_intron_nodes()
        for exon_seg in exon_segment_objs:
            exon_lend, exon_rend = exon_seg.get_coords()
            exon_seg._mean_coverage = self._get_mean_coverage(exon_lend, exon_rend)

        if LRAA_Globals.DEBUG:
            self.write_intron_exon_splice_graph_bed_files(
                "__final_graph.pretty." + LRAA_Globals.LRAA_MODE, pad=0
            )

        return


## general utility functions used above.


def filter_non_peaky_positions(
    grouped_position_counts, position_counter, contig_acc, contig_strand
):

    grouped_position_counts_kept = list()

    grouped_position_counts = sorted(grouped_position_counts, key=lambda x: x[0])

    if LRAA_Globals.DEBUG:
        ofh = open("__TSS_filter_non_peaky_positions.tsv", "at")

    pseudocount = 1

    window_len = LRAA_Globals.config["TSS_window_read_enrich_len"]
    window_enrichment_factor = LRAA_Globals.config["TSS_window_read_enrich_factor"]

    for grouped_position in grouped_position_counts:
        position = grouped_position[0]
        position_real_count = position_counter[position]

        adjacent_counts = [0, 0]
        for i in range(position - window_len, position + window_len):
            if i != position:
                pos_count = position_counter[i]
                if pos_count > 0:
                    adjacent_counts.append(pos_count)

        median_adjacent_count = (
            statistics.median(adjacent_counts) if len(adjacent_counts) > 0 else 0
        )  # adjacent_counts/(2*window_len)
        pos_frac_counts = (position_real_count + pseudocount) / (
            median_adjacent_count + pseudocount
        )

        kept = pos_frac_counts >= window_enrichment_factor

        if LRAA_Globals.DEBUG:
            print(
                "\t".join(
                    [
                        contig_acc,
                        contig_strand,
                        str(position),
                        str(position_real_count),
                        str(median_adjacent_count),
                        str(pos_frac_counts),
                        str(kept),
                    ]
                ),
                file=ofh,
            )

        if kept:
            grouped_position_counts_kept.append(grouped_position)

    return grouped_position_counts_kept


def aggregate_sites_within_window(
    pos_counter,
    max_distance_between_aggregated_sites,
    min_count_aggregated_site,
    return_members=False,
    nearest_peak=None,
    dense_window=None,
):
    """Group read-end positions into sites.

    Peaks are picked greedily, highest single-position count first (ties: higher
    windowed count), each taking every not-yet-claimed position within
    max_distance_between_aggregated_sites. Returns [position, aggregated_count] per
    site with aggregated_count >= min_count_aggregated_site, or with return_members
    [position, aggregated_count, member_positions].

    nearest_peak (default: config site_grouping_nearest_peak): keep the same peaks but
    give each position to the nearest peak within the window (ties: the earlier-picked
    peak), instead of to whichever peak was picked first. Greedy claiming lets the
    first of two peaks closer than twice the window take starts that sit next to the
    second.

    dense_window (default: config site_position_dense_window; 0 = off): pick peaks in
    two steps instead. Rank read-end positions by the count within +/- dense_window of
    them, highest first; the first unclaimed one names a neighbourhood, and the site is
    the tallest unclaimed position inside it. The tallest single base alone flips
    between graph builds when two read-end clusters lie within one window: a broad
    cluster with more reads loses to a sharper one whose top base is a little taller,
    and the multi-exon-only and all-read builds disagree on which base that is
    (MEASURED, CSK PolyA, PBMC: 26171 at assembly, 26196 at rebuild; the two-step pick
    gives 26171 in both). Windowed mass alone is stable but its centre can fall between
    the clusters, on a base with no read ends.
    """
    if nearest_peak is None:
        nearest_peak = bool(LRAA_Globals.config.get("site_grouping_nearest_peak", False))
    if dense_window is None:
        dense_window = int(LRAA_Globals.config.get("site_position_dense_window", 0) or 0)

    position_count_structs = list()

    for position, count in pos_counter.items():

        position_count_struct = {
            "position": int(position),
            "count": count,
            "selected": False,
            "aggregated_count": count,
            "index": -1,  # updated below after sorting
        }

        position_count_structs.append(position_count_struct)

    # first sort by position and identify max within window distance
    position_count_structs = sorted(position_count_structs, key=lambda x: x["position"])

    # aggregate counts within distance from each candidate site
    num_structs = len(position_count_structs)
    for i, i_struct in enumerate(position_count_structs):
        i_struct["index"] = i

        # look left in window
        j = i - 1
        while j >= 0:
            j_struct = position_count_structs[j]
            if (
                i_struct["position"] - j_struct["position"]
                > max_distance_between_aggregated_sites
            ):
                break
            i_struct["aggregated_count"] += j_struct["count"]
            j = j - 1

        # look right in window
        k = i + 1
        while k < num_structs:
            k_struct = position_count_structs[k]
            if (
                k_struct["position"] - i_struct["position"]
                > max_distance_between_aggregated_sites
            ):
                break
            i_struct["aggregated_count"] += k_struct["count"]
            k += 1

    # now capture the peaks
    peaks = list()  # [peak struct, member positions], in pick order
    agg_count_sorted_position_count_structs = sorted(
        position_count_structs,
        key=lambda x: (x["count"], x["aggregated_count"]),
        reverse=True,
    )

    if dense_window > 0:
        # two-step pick: densest neighbourhood first, then its tallest unclaimed base
        positions_sorted = [st["position"] for st in position_count_structs]
        prefix = [0.0]
        for st in position_count_structs:
            prefix.append(prefix[-1] + st["count"])

        def _span(pos):
            lo = bisect.bisect_left(positions_sorted, pos - dense_window)
            hi = bisect.bisect_right(positions_sorted, pos + dense_window)
            return lo, hi

        for st in position_count_structs:
            lo, hi = _span(st["position"])
            st["dense_count"] = prefix[hi] - prefix[lo]

        centre_order = sorted(
            position_count_structs,
            key=lambda x: (x["dense_count"], x["count"], -x["position"]),
            reverse=True,
        )

        def _peak_iter():
            for c_struct in centre_order:
                if c_struct["selected"]:
                    continue
                lo, hi = _span(c_struct["position"])
                cands = [
                    position_count_structs[n]
                    for n in range(lo, hi)
                    if not position_count_structs[n]["selected"]
                ]
                best = max(
                    cands,
                    key=lambda x: (
                        x["count"],
                        -abs(x["position"] - c_struct["position"]),
                        -x["position"],
                    ),
                )
                best["selected"] = True
                yield best

        peak_source = _peak_iter()
    else:
        peak_source = agg_count_sorted_position_count_structs

    ## reset aggregated counts
    for i_struct in peak_source:
        if i_struct["selected"] and dense_window <= 0:
            # already part of another defined peak
            continue

        i_struct["aggregated_count"] = i_struct["count"]  # reset
        members = [i_struct["position"]]
        i = i_struct["index"]

        # look left in window
        j = i - 1
        while j >= 0:
            j_struct = position_count_structs[j]
            assert i_struct["position"] > j_struct["position"]
            if (
                i_struct["position"] - j_struct["position"]
                > max_distance_between_aggregated_sites
            ):
                break
            if not j_struct["selected"]:
                i_struct["aggregated_count"] += j_struct["count"]
                j_struct["selected"] = True
                members.append(j_struct["position"])
            j -= 1

        # look right in window
        k = i + 1
        while k < num_structs:
            k_struct = position_count_structs[k]
            assert k_struct["position"] > i_struct["position"]
            if (
                k_struct["position"] - i_struct["position"]
                > max_distance_between_aggregated_sites
            ):
                break
            if not k_struct["selected"]:
                i_struct["aggregated_count"] += k_struct["count"]
                k_struct["selected"] = True
                members.append(k_struct["position"])
            k += 1

        peaks.append([i_struct, members])

    if nearest_peak and len(peaks) > 1:
        # same peaks; each position goes to the nearest peak within the window
        pick_order = {id(p[0]): n for n, p in enumerate(peaks)}
        by_pos = sorted((p[0]["position"], pick_order[id(p[0])], p) for p in peaks)
        peak_positions = [x[0] for x in by_pos]
        for p in peaks:
            p[0]["aggregated_count"] = 0
            p[1] = []
        for st in position_count_structs:
            pos = st["position"]
            idx = bisect.bisect_left(peak_positions, pos)
            best = None
            for cand in (idx - 1, idx, idx + 1):
                if 0 <= cand < len(by_pos):
                    ppos, order, peak = by_pos[cand]
                    d = abs(ppos - pos)
                    if d <= max_distance_between_aggregated_sites:
                        key = (d, order)
                        if best is None or key < best[0]:
                            best = (key, peak)
            if best is None:
                continue  # claimed greedily by a peak beyond the window: impossible
            peak = best[1]
            peak[0]["aggregated_count"] += st["count"]
            peak[1].append(pos)

    peak_sites = list()
    for i_struct, members in peaks:
        if i_struct["aggregated_count"] >= min_count_aggregated_site:
            if return_members:
                peak_sites.append(
                    [i_struct["position"], i_struct["aggregated_count"], sorted(members)]
                )
            else:
                peak_sites.append([i_struct["position"], i_struct["aggregated_count"]])

    return peak_sites


def append_log_file(filename, genome_features_list):

    with open(filename, "a") as ofh:
        for feature in genome_features_list:
            print(feature.get_bed_row(), file=ofh)


def write_pos_counter_info(filename, position_counter, contig_acc, contig_strand):

    position_counts = list(position_counter.items())
    position_counts = sorted(position_counts, key=lambda x: x[0])

    with open(filename, "at") as ofh:
        for position, count in position_counts:
            print(
                "\t".join([contig_acc, str(position), contig_strand, str(count)]),
                file=ofh,
            )

    return


#############
## unit tests
#############


def test_aggregate_sites_within_window():

    pos_counter = {10: 1, 15: 2, 20: 3, 40: 1, 45: 5, 50: 2, 75: 3}

    peaks = aggregate_sites_within_window(pos_counter, 5, 3)

    expected_peaks = [[45, 8], [15, 6], [75, 3]]

    assert (
        peaks == expected_peaks
    ), "Error, peaks {} differs from expected peaks {}".format(peaks, expected_peaks)
