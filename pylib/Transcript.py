#!/usr/bin/env python3

import sys, re, os
from collections import defaultdict
from GenomeFeature import GenomeFeature
import Scored_path
import LRAA_Globals
import Util_funcs
from gene_symbol_utils import combine_gene_name_and_id
import logging
import gzip

logger = logging.getLogger(__name__)


class Transcript(GenomeFeature):

    trans_id_counter = 0
    meta_ignore = [
        "gene_id",
        "transcript_id",
        "TSS",
        "PolyA",
        "TSS_read_count",
        "PolyA_read_count",
        # Re-emitted by to_GTF_format via their accessors, which already fall back
        # to an imported _meta value; writing _meta too would duplicate the key.
        "InternalPriming",
        "PolyA_IP_spared",
        "PAS",
        "PAS_offset",
        # An input GTF's TPM is a rate against a library this run never measured.
        # It is neither consumed nor re-exported: this run computes its own TPM.
        "TPM",
        # Reference identity (ref_splice_pattern_reprieve, ref_supported_monoexonic):
        # parsed into the model and re-emitted from it, like InternalPriming.
        "splice_hash",
        "ref_splice_pattern",
        "ref_FSM_reads",
        "ref_supported",
    ]

    def __init__(self, contig_acc, segment_coordinates_list, orient):

        segment_coordinates_list = sorted(segment_coordinates_list, key=lambda x: x[0])
        segment_coordinates_list = _merge_short_deletions(
            segment_coordinates_list, LRAA_Globals.config["read_aln_gap_merge_int"]
        )

        trans_lend = segment_coordinates_list[0][0]
        trans_rend = segment_coordinates_list[-1][1]

        super().__init__(contig_acc, trans_lend, trans_rend, orient)

        self._orient = orient
        self._exon_segments = segment_coordinates_list

        Transcript.trans_id_counter += 1

        self._id = ":".join(
            [
                contig_acc,
                str(trans_lend),
                str(trans_rend),
                "N:{}".format(Transcript.trans_id_counter),
                orient,
            ]
        )

        self._transcript_id = "t.{}".format(
            self._id
        )  # should reset to something more useful
        self._gene_id = "g.{}".format(self._id)  # ditto above

        self._meta = dict()

        # can import features from GTF feature attributes
        self._imported_has_TSS = None  # if parsed info from gtf, set True/False
        self._imported_has_POLYA = None
        # Immutable source annotation provenance used by merge tracking.
        # These should reflect what was present in the input GTF, regardless of
        # later remapping-derived boundary refresh.
        self._source_has_annotated_TSS = None
        self._source_has_annotated_POLYA = None
        # Source-reference transcript IDs whose final splice-graph paths are
        # structurally contained by this reconstructed isoform.
        self._source_reference_transcript_ids = set()
        self._TSS_read_count = None
        self._PolyA_read_count = None

        self._likely_internal_primed = None
        # GenomeFeature.PolyAsite.IP_SPARED_* when the 3' end was kept although A-rich
        self._polyA_IP_spared = None
        self._polyA_signal = None          # canonical PAS hexamer, transcript sense
        self._polyA_signal_offset = None   # signed nt from the 3' end to its first base

        self._scored_path_obj = (
            None  # optional - useful if transcript obj was built based on a scored path
        )

        # Insertion-ordered set of the multipaths supporting this structure.
        # A dict, not a set: MultiPath has no __hash__, so a set of them
        # iterates in memory-address order, and _estimate_isoform_read_support
        # accumulates `frac_mp_assignment * mp_support_weight` over exactly this
        # container.  Float addition is not associative, so address order
        # perturbed each isoform fraction in its low bits, which then reordered
        # the weakest-first isoform-fraction filter and changed which isoform
        # was deleted.  Values are unused; only key order matters.
        #
        # The insertion order is load-bearing, not incidental.  Ordering this
        # container makes the sum reproducible because it fixes the order, not
        # because the arithmetic became exact.  Swapping it for a different
        # ordered container, or sorting it on some other key, changes the low
        # bits of every isoform fraction and can change which isoform the
        # weakest-first filter deletes -- silently, with no test failing in
        # between.  Do not "tidy" this into a set or reorder the inserts.
        self.multipaths_evidence_assigned = dict()

        self._multipaths_evidence_weights = dict()

        self._multipath = (
            None  # multipath obj (when transcript is constructed based on a multipath)
        )
        self._simplepath = (
            None  # multipath obj (when transcript is constructed based on a multipath)
        )

        self._read_counts_assigned = None  # set during expression quantification

        self._isoform_fraction = None  # set during expression quantification

        # cleared when this isoform's intron chain matches a reference model exactly
        self._has_novel_splice_pattern = True

        # Reference identity written to and read from GTFs. None means not recorded:
        # a model of a run with ref_splice_pattern_reprieve off, or a GTF row without
        # the attribute (a reference annotation, or an LRAA GTF from before v0.50.0).
        #   _ref_splice_pattern: multi-exon models, whether the intron chain is a
        #     reference chain.
        #   _ref_FSM_reads: reads of the full bam carrying exactly that reference chain.
        #   _ref_supported: single-exon models, ReferenceSupport.assign_ref_supported_monoexonic.
        self._ref_splice_pattern = None
        self._ref_FSM_reads = None
        self._ref_supported = None
        # Set by the GTF parser from column 2: "LRAA_guide_model" for an LRAA-produced
        # row, "reference_annotation" otherwise. None for a model this run built.
        self._guide_class = None

        # {(intron_lend, intron_rend): spliced reads supporting it} from the graph the
        # model was reconstructed in; None per intron when that graph did not hold it.
        # Set on ME models before they become the SE read encapsulation mask, so the SE
        # pass can weigh a junction's support against the unspliced reads through it.
        self._intron_read_support = None

        self._cdna_len = 0
        for exon_segment in segment_coordinates_list:
            self._cdna_len += exon_segment[1] - exon_segment[0] + 1

        return

    ## getters

    def get_exon_segments(self):
        return self._exon_segments.copy()

    def get_meta(self):
        """
        Returns a shallow copy of the transcript metadata dictionary.
        Useful for extracting provenance like source GTF or other annotations
        added during parsing.
        """
        return dict(self._meta) if self._meta is not None else {}

    def record_cluster_kept_site(self, site_obj, kind):
        """Name in the GTF the cell clusters that kept this model's TSS or PolyA site
        (cell-type aware site pruning; attribute TSS_cluster_kept / PolyA_cluster_kept)."""
        clusters = getattr(site_obj, "cluster_kept", None)
        if clusters:
            if self._meta is None:
                self._meta = dict()
            self._meta[f"{kind}_cluster_kept"] = ",".join(clusters)

    def record_cluster_kept_isoform(self, clusters):
        """Name in the GTF the cell clusters whose reads kept this model through the
        isoform-fraction filter (isoform_cell_clusters_reprieve; attribute
        isoform_cluster_kept)."""
        if clusters:
            if self._meta is None:
                self._meta = dict()
            self._meta["isoform_cluster_kept"] = ",".join(clusters)

    def record_cell_type_intron(self, intron, clusters):
        """Name in the GTF the cell-type specific intron (and its enriched clusters) this
        model was kept for (intron_cell_clusters_guarantee; attribute
        cell_type_intron_kept "lend-rend:clusters", ';'-joined when several)."""
        if self._meta is None:
            self._meta = dict()
        tag = "{}-{}:{}".format(intron[0], intron[1], ",".join(clusters))
        prev = self._meta.get("cell_type_intron_kept")
        self._meta["cell_type_intron_kept"] = tag if not prev else prev + ";" + tag

    def move_terminal_coords(self, new_lend, new_rend):
        """Move the model's outer ends (first exon's lend, last exon's rend), keeping
        its introns. combined_graph_fixed_sites: an SE model's flagged end onto the ME
        site it is absorbed into. Clears the graph path, which belongs to the graph the
        model came from."""
        segs = [list(x) for x in self._exon_segments]
        segs[0][0] = new_lend
        segs[-1][1] = new_rend
        assert all(a <= b for a, b in segs), "moved ends cross: {}".format(segs)
        as_tuple = isinstance(self._exon_segments[0], tuple)
        self._exon_segments = [tuple(x) if as_tuple else x for x in segs]
        self._lend, self._rend = new_lend, new_rend
        self._cdna_len = sum(b - a + 1 for a, b in segs)

    def get_num_exon_segments(self):
        return len(self._exon_segments)

    def is_monoexonic(self):
        return self.get_num_exon_segments() == 1

    def has_introns(self):
        return len(self.get_exon_segments()) > 1

    def get_introns(self):
        intron_coordsets = list()
        exon_segments = self.get_exon_segments()
        if len(exon_segments) > 1:
            exon_segments = sorted(exon_segments, key=lambda x: x[0])
            for i in range(1, len(exon_segments)):
                intron_lend = exon_segments[i - 1][1] + 1
                intron_rend = exon_segments[i][0] - 1
                assert intron_lend < intron_rend
                intron_coordsets.append((intron_lend, intron_rend))
        return intron_coordsets

    def get_exons_string(self):
        return "{}:({}){}".format(
            self.get_contig_acc(), self.get_strand(), self.get_exon_segments()
        )

    def get_introns_string(self):
        return "{}:({}){}".format(
            self.get_contig_acc(), self.get_strand(), self.get_introns()
        )

    def get_strand(self):
        return self._orient

    def get_orient(self):
        return self.get_strand()

    def get_cdna_len(self):
        return self._cdna_len

    def get_transcript_id(self):
        if self._transcript_id is not None:
            return self._transcript_id

        elif "transcript_id" in self._meta:
            return self._meta["transcript_id"]

        else:
            return self._id

    def get_gene_name(self):
        if "gene_name" in self._meta:
            return self._meta["gene_name"]
        else:
            return None

    def get_gtf_tags(self):
        """GTF `tag` values of this transcript and its gene line (empty if none parsed)."""
        return getattr(self, "_gtf_tags", frozenset())

    def get_output_gene_id(self):
        return combine_gene_name_and_id(self.get_gene_name(), self.get_gene_id())

    def get_gene_id(self):
        if self._gene_id is not None:
            return self._gene_id

        elif "gene_id" in self._meta:
            return self._meta["gene_id"]
        else:
            raise RuntimeError("gene_id not set for Transcript obj")

    def get_simple_path(self):
        assert self._simplepath is not None
        assert len(self._simplepath) > 0
        return self._simplepath

    def set_simple_path(self, simple_path):
        assert simple_path is not None
        assert len(simple_path) > 0
        self._simplepath = simple_path

    def clear_simple_path(self):
        self._simplepath = None

    def get_left_boundary_sort_weight(self):
        assert self._simplepath is not None
        if re.match("TSS:|POLYA:", self._simplepath[0]):
            return 1
        else:
            return 0

    def get_right_boundary_sort_weight(self):
        assert self._simplepath is not None
        if re.match("TSS:|POLYA:", self._simplepath[-1]):
            return 1
        else:
            return 0

    def has_annotated_PolyA(self):
        if self._imported_has_POLYA is not None:
            return self._imported_has_POLYA
        else:
            return False

    def has_source_annotated_PolyA(self):
        if self._source_has_annotated_POLYA is not None:
            return self._source_has_annotated_POLYA
        return self.has_annotated_PolyA()

    def has_PolyA(self):

        if self._imported_has_POLYA is not None:
            return self._imported_has_POLYA

        assert self._simplepath is not None
        if re.match("POLYA:", self._simplepath[0]) or re.match(
            "POLYA:", self._simplepath[-1]
        ):
            return True
        else:
            return False

    def has_annotated_TSS(self):
        if self._imported_has_TSS is not None:
            return self._imported_has_TSS
        else:
            return False

    def has_source_annotated_TSS(self):
        if self._source_has_annotated_TSS is not None:
            return self._source_has_annotated_TSS
        return self.has_annotated_TSS()

    def has_TSS(self):

        if self._imported_has_TSS is not None:
            return self._imported_has_TSS

        assert self._simplepath is not None
        if re.match("TSS:", self._simplepath[0]) or re.match(
            "TSS:", self._simplepath[-1]
        ):
            return True
        else:
            return False

    def set_TSS_read_count(self, count):
        self._TSS_read_count = int(count) if count is not None else None

    def get_TSS_read_count(self):
        if self._TSS_read_count is not None:
            return self._TSS_read_count

        # Defensive fallback: if the transcript still carries a boundary TSS node
        # on its simple path, recover the support count directly from the splice graph.
        if self._simplepath is not None:
            for node_id in (self._simplepath[0], self._simplepath[-1]):
                if isinstance(node_id, str) and node_id.startswith("TSS:"):
                    try:
                        sg = self._multipath.get_splice_graph() if self._multipath is not None else None
                        if sg is not None:
                            node_obj = sg.get_node_obj_via_id(node_id)
                            if node_obj is not None:
                                self._TSS_read_count = int(node_obj.get_read_support())
                                return self._TSS_read_count
                    except Exception:
                        pass

        return None

    def set_PolyA_read_count(self, count):
        self._PolyA_read_count = int(count) if count is not None else None

    def get_PolyA_read_count(self):
        if self._PolyA_read_count is not None:
            return self._PolyA_read_count

        # Defensive fallback mirroring get_TSS_read_count().
        if self._simplepath is not None:
            for node_id in (self._simplepath[0], self._simplepath[-1]):
                if isinstance(node_id, str) and node_id.startswith("POLYA:"):
                    try:
                        sg = self._multipath.get_splice_graph() if self._multipath is not None else None
                        if sg is not None:
                            node_obj = sg.get_node_obj_via_id(node_id)
                            if node_obj is not None:
                                self._PolyA_read_count = int(node_obj.get_read_support())
                                return self._PolyA_read_count
                    except Exception:
                        pass

        return None

    def get_boundary_annotations(self):
        """The model's TSS / PolyA claims as they stand: (has_TSS, has_PolyA,
        TSS_read_count, PolyA_read_count), for set_boundary_annotations to put back
        after a remap that must not change them."""
        return (
            self.has_TSS(),
            self.has_PolyA(),
            self.get_TSS_read_count(),
            self.get_PolyA_read_count(),
        )

    def set_boundary_annotations(self, boundary):
        """Pin the TSS / PolyA claims to `boundary` (from get_boundary_annotations),
        whatever the current simple path ends on. Held in the imported-flag slots,
        which has_TSS / has_PolyA consult before the path."""
        has_TSS, has_PolyA, TSS_read_count, PolyA_read_count = boundary
        self._imported_has_TSS = has_TSS
        self._imported_has_POLYA = has_PolyA
        self._TSS_read_count = TSS_read_count if has_TSS else None
        self._PolyA_read_count = PolyA_read_count if has_PolyA else None

    def refresh_boundary_annotations_from_simple_path(self):
        """
        After remapping a transcript onto the current splice graph, boundary
        annotations should be derived from the mapped simple path rather than
        stale imported flags or counts from an earlier representation.
        """
        if self._simplepath is None:
            return

        self._imported_has_TSS = None
        self._imported_has_POLYA = None

        if not self.has_TSS():
            self._TSS_read_count = None

        if not self.has_PolyA():
            self._PolyA_read_count = None

        return

    def set_likely_internal_primed(self, TorF_boolean):
        # indicate if the transcript looks like it's internally primed.
        self._likely_internal_primed = TorF_boolean

    def set_polyA_IP_spared(self, reason):
        """Record why the model's 3' end is kept although it may look internally primed
        (a PolyAsite.IP_SPARED_* value), or None."""
        self._polyA_IP_spared = reason

    def get_polyA_IP_spared(self):
        """PolyAsite.IP_SPARED_* when the model ends at a PolyA site kept despite
        looking internally primed, else None: set explicitly, read off the simple
        path's PolyA node, or imported from the input GTF."""
        # getattr: transcripts unpickled from before this attribute existed
        if getattr(self, "_polyA_IP_spared", None) is not None:
            return self._polyA_IP_spared
        if self._simplepath is not None and self._multipath is not None:
            for node_id in (self._simplepath[0], self._simplepath[-1]):
                if isinstance(node_id, str) and node_id.startswith("POLYA:"):
                    try:
                        sg = self._multipath.get_splice_graph()
                        node_obj = sg.get_node_obj_via_id(node_id) if sg is not None else None
                    except Exception:
                        node_obj = None
                    if node_obj is not None and hasattr(node_obj, "get_ip_spared"):
                        return node_obj.get_ip_spared()
        if self._meta and "PolyA_IP_spared" in self._meta:
            return self._meta["PolyA_IP_spared"]
        return None

    def set_polyA_signal(self, hexamer, offset):
        """Record the canonical polyadenylation signal found upstream of this model's
        3' terminus, or its documented absence.

        `hexamer` is None when the check ran and found nothing, which is emitted as
        PAS "none" rather than by omitting the attribute -- absence of a key would be
        indistinguishable from a GTF written before this existed.
        """
        self._polyA_signal = hexamer
        self._polyA_signal_offset = offset
        self._polyA_signal_evaluated = True

    def has_polyA_signal(self):
        """Was a canonical PAS hexamer found upstream of this model's 3' end?

        False also when the scan never ran, which is the honest answer for a
        model that predates annotation rather than one measured and found bare.
        Callers wanting to tell those apart should read the PAS attribute, which
        distinguishes "none" from absent.
        """
        return getattr(self, "_polyA_signal", None) is not None

    def get_polyA_signal(self):
        """The PAS hexamer in the terms the GTF reports it, or None if unknown.

        "none" means the scan ran and found nothing; None means it never ran and no
        value was imported, which is why those two cases must not be folded together.
        A measured value wins over an imported one: the import exists so a value
        written by an earlier run survives a pass that did not re-evaluate it.
        """
        if getattr(self, "_polyA_signal_evaluated", False):
            return self._polyA_signal if self._polyA_signal is not None else "none"
        if self._meta and "PAS" in self._meta:
            return str(self._meta["PAS"])
        return None

    def get_polyA_signal_offset(self):
        """Offset of the PAS hexamer from the 3' end, or None when there is no hexamer.

        Follows get_polyA_signal's precedence, so the offset can never come from a
        different source than the motif it describes.
        """
        if getattr(self, "_polyA_signal_evaluated", False):
            return self._polyA_signal_offset
        if self._meta and "PAS" in self._meta and "PAS_offset" in self._meta:
            return self._meta["PAS_offset"]
        return None

    def get_likely_internal_primed(self):
        """Does this model's 3' end look like an oligo-dT artifact? None if unassessed."""
        if self._likely_internal_primed is not None:
            return self._likely_internal_primed
        if self._meta and "InternalPriming" in self._meta:
            return self._meta["InternalPriming"]
        return None

    def __repr__(self):

        text = "Transcript: {} {}-{} [{}] {} {} segs: {}".format(
            self._contig_acc,
            self._lend,
            self._rend,
            self._orient,
            self.get_transcript_id(),
            self.get_gene_id(),
            self._exon_segments,
        )
        if self._simplepath is not None:
            text += " {} ".format(self._simplepath)

        if self._meta is not None and len(self._meta) > 0:
            text += "\t" + str(self._meta)

        return text

    def set_scored_path_obj(self, scored_path_obj):
        assert type(scored_path_obj) == Scored_path.Scored_path
        self._scored_path_obj = scored_path_obj

    def set_gene_id(self, gene_id):
        self._gene_id = gene_id

    def set_transcript_id(self, transcript_id):
        self._transcript_id = transcript_id

    def add_meta(self, meta_key, meta_val=None):

        if self._meta == None:
            self._meta = dict()

        if meta_val is None and type(meta_key) == dict:
            self._meta = meta_key.copy()

        elif meta_val is not None:
            self._meta[meta_key] = meta_val
        else:
            raise RuntimeError("Error: not sure how to handle input params")

        return

    def get_multipaths_evidence_assigned(self):
        return list(self.multipaths_evidence_assigned)

    def contains_reference_model(self):
        """True when a reference model is structurally contained by this isoform.

        Distinct from has_novel_splice_pattern(): an isoform that extends a reference
        model contains it, yet its own splice pattern is novel."""
        return bool(self._source_reference_transcript_ids)

    def get_source_reference_transcript_ids(self):
        return self._source_reference_transcript_ids.copy()

    def set_source_reference_transcript_ids(self, transcript_ids):
        self._source_reference_transcript_ids = set(transcript_ids)

    def has_novel_splice_pattern(self):
        """True unless this isoform's intron chain exactly matches a reference model.

        Monoexonic isoforms have no intron chain to match and are always novel here."""
        return self._has_novel_splice_pattern

    def set_has_novel_splice_pattern(self, boolean_val: bool):
        self._has_novel_splice_pattern = boolean_val

    # Reference identity. The getattr defaults cover transcripts unpickled from before
    # these attributes existed.

    def get_splice_hash(self):
        """Hash of the intron chain (None when monoexonic): the one
        differentiate_known_vs_novel_isoforms and Pretty_alignment.get_splice_hashcode
        match chains by, and quant reports as transcript_splice_hash_code."""
        if not self.has_introns():
            return None
        return Util_funcs.get_hash_code(self.get_introns_string())

    def get_ref_splice_pattern(self):
        """Whether the intron chain is recorded as a reference chain: True / False, or
        None when not recorded (see __init__)."""
        return getattr(self, "_ref_splice_pattern", None)

    def set_ref_splice_pattern(self, boolean_val):
        self._ref_splice_pattern = boolean_val

    def get_ref_FSM_reads(self):
        """Reads of the full bam carrying exactly this model's reference chain, or None."""
        return getattr(self, "_ref_FSM_reads", None)

    def set_ref_FSM_reads(self, num_reads):
        self._ref_FSM_reads = num_reads

    def is_ref_supported(self):
        return bool(getattr(self, "_ref_supported", None))

    def get_ref_supported(self):
        """Single-exon models: True / False, or None when not recorded."""
        return getattr(self, "_ref_supported", None)

    def set_ref_supported(self, boolean_val):
        self._ref_supported = boolean_val

    def is_LRAA_guide_model(self):
        return getattr(self, "_guide_class", None) == "LRAA_guide_model"

    def is_reference_annotation_model(self):
        return getattr(self, "_guide_class", None) == "reference_annotation"

    def is_reference_splice_pattern_source(self):
        """As a guide model: whether its intron chain is a reference chain.

        A reference annotation row always is. An LRAA-produced row is a model that was
        built from reads, so only its own recorded call counts: ref_splice_pattern
        "True" yes, "False" (a chain that was novel in the run that wrote it) no. An
        LRAA row without the attribute is refused by
        ReferenceSupport.validate_guide_transcripts unless allow_unflagged_LRAA_guide,
        which counts it as a reference."""
        if not self.has_introns():
            return False
        if self.is_LRAA_guide_model():
            if self.get_ref_splice_pattern() is None:
                return bool(LRAA_Globals.config["allow_unflagged_LRAA_guide"])
            return self.get_ref_splice_pattern()
        return True

    def is_reference_single_exon_source(self):
        """As a guide model: whether this single-exon transcript stands for a reference
        single-exon transcript (a reference annotation row, or an LRAA row flagged
        ref_supported "True"; an unflagged LRAA row as in
        is_reference_splice_pattern_source)."""
        if self.has_introns():
            return False
        if self.is_LRAA_guide_model():
            if self.get_ref_supported() is None:
                return bool(LRAA_Globals.config["allow_unflagged_LRAA_guide"])
            return self.get_ref_supported()
        return True

    def add_multipaths_evidence_assigned(self, multipaths):
        if self.multipaths_evidence_assigned is None:
            self.multipaths_evidence_assigned = dict()

        if isinstance(multipaths, (list, set, tuple)):
            for multipath in multipaths:
                self.multipaths_evidence_assigned.setdefault(multipath, None)

        else:
            self.multipaths_evidence_assigned.setdefault(multipaths, None)

        self._ensure_multipaths_have_weights()

    def set_multipaths_evidence_weights(self, mp_weights: dict):
        for mp, weight in mp_weights.items():
            self._multipaths_evidence_weights[mp] = weight

    def _ensure_multipaths_have_weights(self):
        for mp in self.multipaths_evidence_assigned:
            if mp not in self._multipaths_evidence_weights:
                self._multipaths_evidence_weights[mp] = 1.0

    def get_multipath_weight(self, multipath):
        assert (
            multipath in self._multipaths_evidence_weights
        ), "Error, not finding multipath {} in mp weights for transcript {}".format(
            multipath, self.get_transcript_id()
        )
        return self._multipaths_evidence_weights[multipath]

    def has_multipath_as_evidence(self, multipath):
        return multipath in self.multipaths_evidence_assigned

    def absorb_other_transcript_multipaths(self, other_transcript):

        assert isinstance(other_transcript, Transcript)

        other_transcript_mps = other_transcript.get_multipaths_evidence_assigned()
        for other_mp in other_transcript_mps:
            other_mp_weight = other_transcript.get_multipath_weight(other_mp)

            if self.has_multipath_as_evidence(other_mp):
                this_mp_weight = self.get_multipath_weight(other_mp)
                if this_mp_weight < other_mp_weight:
                    # use higher weight
                    self.set_multipaths_evidence_weights({other_mp: other_mp_weight})
            else:
                # add as new evidence
                self.set_multipaths_evidence_weights({other_mp: other_mp_weight})
                self.add_multipaths_evidence_assigned(other_mp)

    def prune_reftranscript_as_evidence(self):

        mps = self.get_multipaths_evidence_assigned()
        for mp in mps:
            mp.prune_reftranscript_as_evidence()

    def set_read_counts_assigned(self, read_counts):
        self._read_counts_assigned = read_counts

    def get_read_counts_assigned(self):
        """Reads quantification assigned to this model, asserting quant has run.

        Differs from get_assigned_read_count() only in the unquantified case: this
        raises when the count is None, so its callers get a loud failure if they read
        it before quant, whereas the floor's accessor answers 0.0 for a model quant
        never reached.
        """

        assert (
            self._read_counts_assigned is not None
        ), "Error, read counts assigned is None - maybe quant not run yet? " + str(self)
        return self._read_counts_assigned

    def get_assigned_read_count(self):
        """Reads quantification assigned to this model. Always a read count.

        Unlike get_read_counts_assigned() this never substitutes an input GTF's TPM
        attribute, which is a rate against a library this run did not measure and is
        not comparable to a read threshold. A model that has not been quantified has
        no assigned reads, which is the honest answer for a floor to act on rather
        than an imported number standing in for one.
        """

        if self._read_counts_assigned is None:
            return 0.0
        return self._read_counts_assigned

    def get_TPM(self):
        return self.get_expr_fraction() * 1e6

    def get_expr_fraction(self):
        return self.get_read_counts_assigned() / LRAA_Globals.config["num_total_reads"]

    def set_isoform_fraction(self, frac):
        self._isoform_fraction = frac

    def get_isoform_fraction(self):
        assert (
            self._isoform_fraction is not None
        ), "Error, isoform fraction is None - maybe quant not run yet?"
        return self._isoform_fraction

    def set_intron_read_support(self, intron_read_support):
        self._intron_read_support = dict(intron_read_support)

    def get_intron_read_support(self):
        # getattr: transcripts unpickled from before this attribute existed
        return getattr(self, "_intron_read_support", None)

    def get_assembly_read_support(self):
        """Read weight the assembly built this model from (kept through lighten()),
        or None if it was never recorded."""
        if getattr(self, "_assembly_read_support", None) is not None:
            return self._assembly_read_support
        if self.multipaths_evidence_assigned:
            return sum(mp.get_read_weight() for mp in self.multipaths_evidence_assigned)
        return None

    def lighten(self):
        # lighten transcript by removing nonessential memory allocs
        # keep the assembly read support (read weight of the multipaths this model was
        # built from) as a number: min_SE_to_overlapping_ME_support_ratio reads it
        if (
            LRAA_Globals.config.get("min_SE_to_overlapping_ME_support_ratio", 0)
            and getattr(self, "_assembly_read_support", None) is None
        ):
            self._assembly_read_support = sum(
                mp.get_read_weight() for mp in self.multipaths_evidence_assigned
            )
        self._scored_path_obj = None
        self._multipath = None
        self.init_quant_info()

    def to_GTF_format(self, include_TPM=False):

        ## transcript line:

        gtf_text = ""

        gtf_text += "\t".join(
            [
                self._contig_acc,
                "LRAA",
                "transcript",
                str(self._lend),
                str(self._rend),
                ".",
                self._orient,
                ".",
                'gene_id "{}"; transcript_id "{}";'.format(
                    self.get_output_gene_id(), self.get_transcript_id()
                ),
            ]
        )

        if self._meta:
            for meta_key in sorted(self._meta.keys()):
                if meta_key not in Transcript.meta_ignore:
                    gtf_text += ' {} "{}";'.format(meta_key, self._meta[meta_key])

        # include other transcript features
        misc_transcript_features = dict()
        if include_TPM:
            misc_transcript_features["TPM"] = "{:.3f}".format(self.get_TPM())

        misc_transcript_features["PolyA"] = str(self.has_PolyA())
        misc_transcript_features["TSS"] = str(self.has_TSS())
        if self.get_PolyA_read_count() is not None:
            misc_transcript_features["PolyA_read_count"] = str(
                self.get_PolyA_read_count()
            )
        if self.get_TSS_read_count() is not None:
            misc_transcript_features["TSS_read_count"] = str(self.get_TSS_read_count())

        # Reference identity, written only when recorded, so a run with the rules off
        # writes what v0.49.0 wrote and an imported row is re-emitted as it came.
        if self.has_introns():
            if self.get_ref_splice_pattern() is not None:
                misc_transcript_features["splice_hash"] = self.get_splice_hash()
                misc_transcript_features["ref_splice_pattern"] = str(
                    self.get_ref_splice_pattern()
                )
                if self.get_ref_splice_pattern() and self.get_ref_FSM_reads() is not None:
                    misc_transcript_features["ref_FSM_reads"] = str(
                        self.get_ref_FSM_reads()
                    )
        elif self.get_ref_supported() is not None:
            misc_transcript_features["ref_supported"] = str(self.get_ref_supported())

        # Internal priming annotation, and the canonical PAS upstream of the 3' end.
        # The two are independent: InternalPriming asks whether the genome DOWNSTREAM
        # looks like an oligo-dT template, PAS asks whether the signal a real cleavage
        # site needs is present UPSTREAM.  A terminus can carry both.  The measured-then-
        # imported precedence lives in the accessors so every reader resolves it the
        # same way; duplicating it here is how the two drift apart.
        internal_primed = self.get_likely_internal_primed()
        if internal_primed is not None:
            misc_transcript_features["InternalPriming"] = str(internal_primed)
        ip_spared = self.get_polyA_IP_spared()
        if ip_spared is not None:
            misc_transcript_features["PolyA_IP_spared"] = str(ip_spared)

        polyA_signal = self.get_polyA_signal()
        if polyA_signal is not None:
            misc_transcript_features["PAS"] = str(polyA_signal)
            polyA_signal_offset = self.get_polyA_signal_offset()
            if polyA_signal_offset is not None:
                misc_transcript_features["PAS_offset"] = str(polyA_signal_offset)

        for misc_feature, misc_val in misc_transcript_features.items():
            gtf_text += ' {} "{}";'.format(misc_feature, misc_val)

        gtf_text += "\n"

        for segment in self._exon_segments:
            gtf_text += (
                "\t".join(
                    [
                        self._contig_acc,
                        "LRAA",
                        "exon",
                        str(segment[0]),
                        str(segment[1]),
                        ".",
                        self._orient,
                        ".",
                        'gene_id "{}"; transcript_id "{}";'.format(
                            self.get_output_gene_id(), self.get_transcript_id()
                        ),
                    ]
                )
                + "\n"
            )

        if self._scored_path_obj:
            # include construction info as comments.
            gtf_text += "# derived from scored path obj:\n"

            mpgn_list = self._scored_path_obj.get_path_mpgn_list()
            for mpgn in mpgn_list:
                gtf_text += "# " + str(mpgn) + "\n"

            gtf_text += "\n"

        return gtf_text

    def init_quant_info(self):
        self.multipaths_evidence_assigned = dict()
        self._multipaths_evidence_weights = dict()
        self._read_counts_assigned = None
        self._isoform_fraction = None

        return

    @staticmethod
    def structural_sort_key(transcript):
        """Total ordering key derived only from a transcript's structure.

        Used wherever output identifiers or grouping must not depend on the order in
        which transcripts happen to arrive; splice-graph node objects hash by identity,
        so upstream set iteration order varies between processes.

        The exon coordinates, compared as numbers, decide ties on span and length.
        The simple path comes last, only for identical exon structures: its node ids
        ("E:4021", "I:3377", ...) come from class-level counters that keep counting
        across every contig a process handles, so they record processing history, not
        structure -- and as text "E:1000" sorts before "E:999". With the path ahead of
        the exons, the same contig merged alone and after other contigs numbered two
        equal-span, equal-length isoforms of a gene in opposite orders."""
        lend, rend = transcript.get_coords()
        try:
            simple_path = transcript.get_simple_path()
        except Exception:
            simple_path = None
        simple_path_str = (
            ",".join(str(node_id) for node_id in simple_path) if simple_path else ""
        )
        exon_coords = tuple(
            (int(seg_lend), int(seg_rend))
            for seg_lend, seg_rend in transcript.get_exon_segments()
        )
        return (
            lend,
            rend,
            transcript.get_cdna_len(),
            exon_coords,
            simple_path_str,
        )

    @classmethod
    def _cluster_sort_key(cls, cluster):
        member_keys = sorted(cls.structural_sort_key(t) for t in cluster)
        return (
            member_keys[0][0],
            max(key[1] for key in member_keys),
            len(member_keys),
            tuple(member_keys),
        )

    @classmethod
    def recluster_transcripts_to_genes(cls, transcripts, contig_acc, contig_strand):
        import networkx as nx
        from typing import Hashable, List, Dict

        # Sort by structure so cluster membership and the identifiers assigned below
        # are reproducible regardless of the order transcripts were reconstructed in.
        transcripts = sorted(transcripts, key=cls.structural_sort_key)

        # Build first-pass graph linking transcripts sharing any simple path node
        G = nx.Graph()
        G.add_nodes_from(range(len(transcripts)))
        seen: Dict[Hashable, int] = {}
        for i, t in enumerate(transcripts):
            sp = t.get_simple_path()
            for nid in set(sp):
                if nid in seen:
                    G.add_edge(seen[nid], i)
                else:
                    seen[nid] = i

        # sorted(), not the raw set networkx hands back.  comp is a set of INDICES into
        # the contig-wide structural sort above, and CPython iterates a set of ints in
        # ascending "value mod table_size" order -- so restricting a run to a subrange
        # shifts every index by a constant and ROTATES each cluster's member order.  That
        # order becomes igraph vertex ids in partition_with_leiden, and Leiden is
        # order-sensitive (the seed fixes the RNG, not the labelling), so the same
        # transcripts were being called as different genes depending on how much of the
        # contig was processed -- and every isoform filter is gene-scoped.  Sorting by
        # index restores the cluster's own structural_sort_key order, which is intrinsic
        # to its members and therefore extent-invariant.
        initial_clusters = [
            [transcripts[i] for i in sorted(comp)]
            for comp in nx.connected_components(G)
        ]

        # Optional debug export of initial cluster memberships
        try:
            debug_init_clusters = LRAA_Globals.config.get("debug_write_init_clusters", True)
        except Exception:
            debug_init_clusters = True
        if debug_init_clusters:
            # Write TSV: cluster_index (1-based) \t size \t transcript_ids (comma-separated)
            with open("__init_clusters.tsv", "wt") as fh_dbg:
                print("cluster_index\tsize\ttranscript_ids", file=fh_dbg)
                for idx, clust in enumerate(initial_clusters, start=1):
                    tids = [t.get_transcript_id() for t in clust]
                    print(f"{idx}\t{len(clust)}\t{','.join(tids)}", file=fh_dbg)

        # Overlap thresholds
        min_overlap_shorter_frac = LRAA_Globals.config.get(
            "min_recluster_overlap_shorter_iso_frac", 0.50
        )
        min_overlap_longer_frac = LRAA_Globals.config.get(
            "min_recluster_overlap_longer_iso_frac", 0.10
        )

        def transcript_overlap_len(t1: 'Transcript', t2: 'Transcript') -> int:
            def merge_intervals(exons):
                merged = []
                for a, b in sorted(exons):
                    if not merged or a > merged[-1][1] + 1:
                        merged.append([a, b])
                    else:
                        if b > merged[-1][1]:
                            merged[-1][1] = b
                return merged

            m1 = merge_intervals(t1.get_exon_segments())
            m2 = merge_intervals(t2.get_exon_segments())
            i = j = 0
            ov = 0
            while i < len(m1) and j < len(m2):
                a1, b1 = m1[i]
                a2, b2 = m2[j]
                if b1 < a2:
                    i += 1
                elif b2 < a1:
                    j += 1
                else:
                    ov += min(b1, b2) - max(a1, a2) + 1
                    if b1 < b2:
                        i += 1
                    elif b2 < b1:
                        j += 1
                    else:
                        i += 1
                        j += 1
            return ov

        def transcript_len(t: 'Transcript') -> int:
            return t.get_cdna_len()

        refined_clusters: List[List['Transcript']] = []
        # Progress bar (tqdm) expected to be available
        from tqdm import tqdm  # type: ignore
        cluster_iter = tqdm(
            initial_clusters,
            desc=f"Reclustering transcripts {contig_acc}({contig_strand})",
            unit="cluster",
        )

        for cluster in cluster_iter:
            if logger.isEnabledFor(logging.INFO):
                logger.info(
                    "recluster: processing initial cluster of %d transcripts (contig=%s strand=%s)",
                    len(cluster),
                    contig_acc,
                    contig_strand,
                )
            # Indexed: LRAA_Globals.config defines these keys, so a .get() fallback
            # here would be a competing default that wins silently when one is absent.
            use_comm = bool(LRAA_Globals.config["use_community_clustering"])
            max_for_leiden = int(
                LRAA_Globals.config["max_transcripts_for_community_clustering"]
            )
            if len(cluster) == 1:
                refined_clusters.append(cluster)
            elif use_comm and len(cluster) <= max_for_leiden:
                if logger.isEnabledFor(logging.INFO):
                    logger.info(
                        "recluster: using Leiden for cluster of %d transcripts (threshold=%d)",
                        len(cluster),
                        max_for_leiden,
                    )
                # Leiden community clustering branch (fatal on failure)
                from GeneCommunityCluster import partition_with_leiden
                membership = partition_with_leiden(
                    cluster,
                    contig_acc,
                    contig_strand,
                    resolution=LRAA_Globals.config["community_resolution"],
                    seed=LRAA_Globals.config["community_random_seed"],
                )
                comm_to_indices = defaultdict(list)
                for idx, cid in enumerate(membership):
                    comm_to_indices[cid].append(idx)
                for cid in sorted(comm_to_indices.keys()):
                    comp_transcripts = [cluster[i] for i in comm_to_indices[cid]]
                    refined_clusters.append(comp_transcripts)
            else:
                if use_comm and len(cluster) > max_for_leiden:
                    logger.info(
                        "recluster: skipping Leiden due to size (%d > %d); using DSU fallback",
                        len(cluster),
                        max_for_leiden,
                    )
                elif not use_comm:
                    logger.info(
                        "recluster: community clustering disabled; using DSU fallback for cluster of %d",
                        len(cluster),
                    )
                # Use modular DSU-based partitioning from GeneCommunityCluster
                from GeneCommunityCluster import partition_with_dsu
                membership = partition_with_dsu(cluster, contig_acc, contig_strand)
                comp_to_indices = defaultdict(list)
                for idx, cid in enumerate(membership):
                    comp_to_indices[cid].append(idx)
                if logger.isEnabledFor(logging.INFO):
                    logger.info(
                        "recluster: DSU fallback produced %d subcomponents",
                        len(comp_to_indices),
                    )
                for cid in sorted(comp_to_indices.keys()):
                    comp_transcripts = [cluster[i] for i in comp_to_indices[cid]]
                    refined_clusters.append(comp_transcripts)

        # Number genes and isoforms from structure alone: clusters left to right along
        # the contig, isoforms within a cluster by their own coordinates. Identifiers
        # are then reproducible across runs, and comp-1 is the leftmost locus.
        refined_clusters = sorted(refined_clusters, key=cls._cluster_sort_key)

        revised_transcripts = []
        for i, cluster in enumerate(refined_clusters):
            new_gene_id = f"g:{contig_acc}:{contig_strand}:comp-{i+1}"
            for j, t in enumerate(sorted(cluster, key=cls.structural_sort_key)):
                new_transcript_id = (
                    f"t:{contig_acc}:{contig_strand}:comp-{i+1}:iso-{j+1}"
                )
                t.set_gene_id(new_gene_id)
                t.set_transcript_id(new_transcript_id)
                revised_transcripts.append(t)

        return revised_transcripts

class GTF_contig_to_transcripts:

    @classmethod
    def parse_GTF_to_Transcripts(
        cls,
        gtf_filename,
        chr_restrict=None,
        strand_restrict=None,
        lend_restrict=None,
        rend_restrict=None,
        strand_default=None,
    ):
        # strand_default supplies a strand for records whose GTF strand field is
        # neither '+' nor '-'.  Left None, such a record raises, which is the right
        # default for anything that feeds assembly or quant.  The LRAA multipath
        # debug dumps (__mpgns.*.gtf) write '?' because the dump has no strand to
        # write, and visual inspection of those is the one case where supplying it
        # externally is legitimate.

        gene_id_to_meta = defaultdict(dict)
        transcript_id_to_meta = defaultdict(dict)
        # GTF `tag` attributes (GENCODE repeats the key, e.g. tag "basic"; tag
        # "readthrough_transcript"), which _parse_info's dict keeps only the last of.
        # Held apart from meta so nothing that writes meta back out changes.
        transcript_id_to_tags = defaultdict(set)
        gene_id_to_tags = defaultdict(set)
        transcript_id_to_genome_info = defaultdict(dict)

        # Transcripts with at least one feature row outside a restricted region.
        # Their contained rows are parsed and then discarded after grouping, because
        # keeping them would yield a transcript truncated to the window.
        uncontained_transcript_ids = set()

        local_debug = False

        opener = gzip.open if re.search("\\.gz$", gtf_filename) is not None else open

        with opener(gtf_filename, "rt") as fh:
            for line in fh:
                if line[0] == "#":
                    continue
                line = line.rstrip()

                if not re.match("\\w", line):
                    continue
                vals = line.split("\t")
                if len(vals) < 9:
                    logger.warn(
                        "GTF line has fewer fields than expected. Skipping. {}".format(
                            line
                        )
                    )
                    continue

                contig = vals[0]
                feature_type = vals[2]
                lend = int(vals[3])
                rend = int(vals[4])
                strand = vals[6]

                if chr_restrict is not None:
                    if chr_restrict != contig:
                        if local_debug:
                            logger.debug(
                                "skipping {} since contig {} != restricted to {}".format(
                                    line, contig, chr_restrict
                                )
                            )
                        continue

                if strand_restrict is not None:
                    if strand != strand_restrict:
                        if local_debug:
                            logger.debug(
                                "skipping {} since strand {} != restricted to {}".format(
                                    line, strand, strand_restrict
                                )
                            )
                        continue

                # Containment is a property of a transcript's whole span, and a
                # per-row test cannot enforce it.  Skipping only the rows outside the
                # window leaves the contained exon rows to populate coords, so the
                # locus does not vanish -- it comes back TRUNCATED: a shorter isoform
                # than the annotation holds, invented by the window and
                # indistinguishable downstream from a real one.  An exon-only GTF
                # truncates with no row crossing a bound at all.
                #
                # So an uncontained row disqualifies its whole transcript and the
                # drop happens after grouping, where the full span is known.
                #
                # Overlap is not the alternative: it would keep the locus in BOTH
                # neighbours and double-count its reads, which is worse for the
                # chunked case containment exists to serve.  Chunked runs need
                # neither, because same-strand gene spans block absolutely and only
                # the gaps between islands are admissible cuts -- see
                # util/misc/extract_contig_region_inputs.py.  A hand-supplied
                # --region carries no such guarantee, which is why this must be safe
                # on its own.
                if lend_restrict is not None and rend_restrict is not None:
                    if lend < lend_restrict or rend > rend_restrict:
                        uncontained_id = cls._parse_info(vals[8]).get("transcript_id")
                        if uncontained_id is not None:
                            uncontained_transcript_ids.add(uncontained_id)
                        if local_debug:
                            logger.debug(
                                "skipping {} as lend {} and rend {} are not within range {}-{}".format(
                                    line, lend, rend, lend_restrict, rend_restrict
                                )
                            )
                        continue

                info = vals[8]
                info_dict = cls._parse_info(info)
                line_tags = (
                    re.findall(r'(?:^|;)\s*tag "([^"]+)"', info) if 'tag "' in info else ()
                )

                if feature_type == "gene":
                    gene_id = info_dict["gene_id"]
                    gene_id_to_meta[gene_id] = info_dict
                    gene_id_to_tags[gene_id].update(line_tags)

                if "transcript_id" not in info_dict:
                    if local_debug:
                        logger.debug(
                            "skipping {} as transcript_id not in info_dict".format(line)
                        )
                    continue

                transcript_id = info_dict["transcript_id"]
                transcript_id_to_tags[transcript_id].update(line_tags)

                if transcript_id not in transcript_id_to_meta:
                    transcript_id_to_meta[transcript_id] = info_dict
                else:
                    transcript_id_to_meta[transcript_id].update(info_dict)

                if feature_type != "exon":
                    continue

                transcript_id_to_genome_info[transcript_id]["contig"] = contig
                transcript_id_to_genome_info[transcript_id]["strand"] = strand
                transcript_id_to_genome_info[transcript_id]["source"] = vals[1]
                if "coords" in transcript_id_to_genome_info[transcript_id].keys():
                    transcript_id_to_genome_info[transcript_id]["coords"].append(
                        [lend, rend]
                    )
                else:
                    transcript_id_to_genome_info[transcript_id]["coords"] = [
                        [lend, rend]
                    ]

        # convert to transcript objects

        contig_to_transcripts = defaultdict(list)
        truncated_transcript_ids = list()

        if LRAA_Globals.DEBUG:
            debug_fh = open("__transcript_gtf_features_parsed.tsv", "wt")

        for transcript_id in transcript_id_to_genome_info:
            # Present here only because some of its rows were contained; the rest
            # were outside the window, so this would be a truncated isoform.
            if transcript_id in uncontained_transcript_ids:
                truncated_transcript_ids.append(transcript_id)
                continue

            transcript_info_dict = transcript_id_to_genome_info[transcript_id]
            contig = transcript_info_dict["contig"]
            strand = transcript_info_dict["strand"]
            if strand not in ("+", "-") and strand_default is not None:
                strand = strand_default
            coords_list = transcript_info_dict["coords"]

            transcript_meta = transcript_id_to_meta[transcript_id]
            gene_id = transcript_meta["gene_id"]
            gene_meta = gene_id_to_meta[gene_id]
            transcript_meta.update(gene_meta)

            # print("Transcript meta: {}".format(str(transcript_meta)))

            transcript_obj = Transcript(contig, coords_list, strand)
            transcript_obj.add_meta(transcript_meta)

            transcript_obj.set_gene_id(gene_id)
            transcript_obj.set_transcript_id(transcript_id)
            transcript_obj._gtf_tags = frozenset(
                transcript_id_to_tags.get(transcript_id, ())
            ) | frozenset(gene_id_to_tags.get(gene_id, ()))

            # GTF column 2 "LRAA" marks a model LRAA wrote (init, cluster, merged and
            # gene-symbol GTFs all keep it); any other source is a reference annotation.
            transcript_obj._guide_class = (
                "LRAA_guide_model"
                if transcript_info_dict.get("source") == "LRAA"
                else "reference_annotation"
            )

            # Reference identity recorded by the run that wrote the GTF.
            if "ref_splice_pattern" in transcript_meta:
                transcript_obj.set_ref_splice_pattern(
                    transcript_meta["ref_splice_pattern"] == "True"
                )
            if "ref_FSM_reads" in transcript_meta:
                transcript_obj.set_ref_FSM_reads(int(transcript_meta["ref_FSM_reads"]))
            if "ref_supported" in transcript_meta:
                transcript_obj.set_ref_supported(transcript_meta["ref_supported"] == "True")

            if "PolyA" in transcript_meta:
                transcript_obj._imported_has_POLYA = (
                    True if transcript_meta["PolyA"] == "True" else False
                )
            else:
                transcript_obj._imported_has_POLYA = False
            transcript_obj._source_has_annotated_POLYA = transcript_obj._imported_has_POLYA

            if "TSS" in transcript_meta:
                transcript_obj._imported_has_TSS = (
                    True if transcript_meta["TSS"] == "True" else False
                )
            else:
                transcript_obj._imported_has_TSS = False
            transcript_obj._source_has_annotated_TSS = transcript_obj._imported_has_TSS

            if "PolyA_read_count" in transcript_meta:
                transcript_obj.set_PolyA_read_count(
                    int(transcript_meta["PolyA_read_count"])
                )

            if "TSS_read_count" in transcript_meta:
                transcript_obj.set_TSS_read_count(int(transcript_meta["TSS_read_count"]))

            # import InternalPriming flag if present so it will be re-exported via to_GTF_format
            if "InternalPriming" in transcript_meta:
                transcript_obj._likely_internal_primed = (
                    True if transcript_meta["InternalPriming"] == "True" else False
                )
            if "PolyA_IP_spared" in transcript_meta:
                transcript_obj.set_polyA_IP_spared(transcript_meta["PolyA_IP_spared"])

            # same for PAS, so a value written by an earlier run survives a
            # quant-only pass rather than being silently dropped on re-export
            if "PAS" in transcript_meta:
                hexamer = transcript_meta["PAS"]
                offset = transcript_meta.get("PAS_offset")
                transcript_obj.set_polyA_signal(
                    None if hexamer in ("none", "None", "") else hexamer,
                    int(offset) if offset not in (None, "", "None") else None,
                )

            contig_to_transcripts[contig].append(transcript_obj)

            if LRAA_Globals.DEBUG:
                print(
                    "\t".join(
                        [contig, gene_id, transcript_id, strand, str(coords_list)]
                    ),
                    file=debug_fh,
                )

        if LRAA_Globals.DEBUG:
            debug_fh.close()

        if truncated_transcript_ids:
            # Not debug-only: the region excluded annotated loci the caller asked
            # for, and nothing downstream can tell they were ever in the GTF.
            logger.warning(
                "%d transcript(s) dropped from %s: partly outside the restricted "
                "region %s-%s, and a partial isoform would be indistinguishable from "
                "a real one. First few: %s",
                len(truncated_transcript_ids),
                os.path.basename(gtf_filename),
                lend_restrict,
                rend_restrict,
                ", ".join(sorted(truncated_transcript_ids)[:5]),
            )

        return contig_to_transcripts

    # private
    @classmethod
    def _parse_info(cls, info):

        info_dict = dict()

        parts = info.split(";")
        for part in parts:
            part = part.strip()
            m = re.match('^(\\S+) \\"([^\\"]+)\\"', part)
            if m is not None:
                token = m.group(1)
                val = m.group(2)

                info_dict[token] = val

        return info_dict


# utility functions


def _merge_short_deletions(segments_list, merge_dist):

    if len(segments_list) == 1:
        return segments_list  # nothing to do here.

    merged_segments_list = list()
    merged_segments_list.append(segments_list[0].copy())

    for segment in segments_list[1:]:
        if segment[0] - merged_segments_list[-1][1] <= merge_dist:
            # merge
            merged_segments_list[-1][1] = segment[1]
        else:
            merged_segments_list.append(segment.copy())

    return merged_segments_list


if __name__ == "__main__":

    # testing gtf parser
    usage = "usage: {} gtf_filename\n\n".format(sys.argv[0])

    if len(sys.argv) < 2:
        exit(usage)

    gtf_filename = sys.argv[1]

    contig_to_transcripts = GTF_contig_to_transcripts.parse_GTF_to_Transcripts(
        gtf_filename
    )

    for contig, transcript_list in contig_to_transcripts.items():
        for transcript_obj in transcript_list:
            print("\t".join([contig, str(transcript_obj)]))

    sys.exit(0)
