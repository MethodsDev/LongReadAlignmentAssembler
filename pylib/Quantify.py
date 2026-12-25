#!/usr/bin/env python3

import sys, os, re
import Transcript
import MultiPath
import MultiPathCounter
import Simple_path_utils as SPU
from collections import defaultdict
import LRAA_Globals
from LRAA_Globals import SPACER, DEBUG
import logging
from math import log
from GenomeFeature import Exon
import Util_funcs
import EM
import time

logger = logging.getLogger(__name__)


class Quantify:

    def __init__(self, run_EM, max_EM_iterations, quant_mode="final"):

        self._run_EM = run_EM  # boolean
        self._max_EM_iterations = max_EM_iterations

        self._path_node_id_to_gene_ids = defaultdict(set)

        # transcript_id -> Transcript, per gene.  A dict rather than a set: no
        # class in pylib defines __hash__, so a set of Transcript objects hashes
        # by id() and iterates in memory-address order, which differs between
        # processes.  Keying by transcript id keeps set semantics (one entry per
        # transcript) while iterating in a stable insertion order.
        self._gene_id_to_transcript_objs = defaultdict(dict)

        # transcript_id -> the one gene_id it belongs to. Backs the uniqueness check in
        # _assign_path_nodes_to_gene, and persists across repeated calls to it so a
        # collision is caught even when the two registrations arrive separately.
        self._gene_id_of_transcript_id = dict()

        self._read_name_to_multipath = dict()

        self._mp_to_transcripts = dict()
        self._unassigned_mp_count_pairs = list()

        # transcript_id -> EM's converged abundance estimate (theta), accumulated across
        # the per-gene EM runs. Retained because a streaming assignment pass has to split a
        # read across compatible isoforms the same way the E-step did, and needs theta to
        # do it.
        #
        # This is NOT the reported isoform_fraction. The M-step forms theta as
        # (C_t + alpha_t) / sum(C_u + alpha_u) with alpha proportional to a transcript's
        # ambiguous read count, while isoform_fraction is recomputed afterwards from the
        # returned counts alone and carries no alpha. They are close, and substituting one
        # for the other would misplace reads worst at genes with many ambiguous reads --
        # the genes whose isoforms are hardest to tell apart.
        #
        # Normalized within the EM UNIT, and that unit is a read-sharing COMPONENT of
        # genes rather than a single gene: quantify() builds the components at
        # Quantify.py:298 and runs one joint EM per component. Fractions computed from
        # theta must therefore use a per-COMPONENT denominator. A consumer that
        # renormalizes per gene gives a read compatible with isoforms of two genes in one
        # component a split summing to 2, which is arithmetically plausible and silent;
        # get_transcript_id_to_component_id() is the grouping to use instead.
        self._transcript_id_to_theta = dict()

        # Whether the aggregate above describes one completed quantify(). Theta being empty is
        # not the same question: with run_EM False an empty aggregate is the correct answer, so
        # emptiness cannot distinguish "no EM" from "never published" or "invalidated". The
        # flag can.
        self._theta_valid = False
        # Component identity, for consumers that re-derive a per-read isoform
        # split.  Rebuilt per quantify() call rather than updated; see there.
        self._transcript_id_to_component_id = dict()
        self._component_id_to_gene_ids = dict()

        # Whether the two maps above describe a completed quantification.  A flag
        # rather than an emptiness check: a successful quantify() always yields at
        # least one component, so empty does mean invalid today, but that follows
        # from an assert 200 lines away and would stop being true the moment
        # someone relaxed it.  Stating it directly costs one line.
        self._component_identity_valid = False

        # Snapshot of the last completed call's return value (transcript_id -> {mp:
        # frac_assigned}), so a later quantify(prior=True) call on this object can
        # carry forward the fractional read-assignment map for a component it skips
        # re-quantifying, before this attribute is itself overwritten by that call.
        self._transcript_to_fractional_read_assignment = dict()

        self._quant_mode = quant_mode

        return

    def quantify(self, splice_graph, transcripts, mp_counter, prior=False):

        # Captured before the invalidation lines immediately below discard them:
        # prior=True asks this call to diff against THIS OBJECT's own last completed
        # quantify() call (run_transcript_assembly reuses one Quantify across its three
        # same-mp_counter draft-mode calls) instead of reassigning/EM'ing every gene from
        # scratch. Only two booleans here -- the containers themselves are read further
        # down below the argument validation, still before anything clears them.
        prior_call_was_valid = self._component_identity_valid
        prior_theta_was_valid = self._theta_valid

        # FIRST executable statements, above the argument validation below. Those asserts
        # index transcripts[0], so quantify(sg, [], mp) raises before anything runs -- and
        # with an invalidation placed after them, a previous call's theta and component
        # identity would both stay readable and marked valid. Same reasoning as restoring
        # validity only at the successful exit: the guard belongs before anything that can
        # fail, not after. Neither assignment can itself fail, so their order relative to
        # each other does not matter; nothing that can fail may precede them.
        self._theta_valid = False
        self._component_identity_valid = False

        assert type(transcripts) == list
        assert type(transcripts[0]) == Transcript.Transcript
        assert type(mp_counter) == MultiPathCounter.MultiPathCounter

        dirty_gene_ids = None
        prior_mp_to_transcripts = None
        prior_unassigned_mps = None
        prior_frac_read_assignment = None
        prior_theta = None

        if prior:
            assert prior_call_was_valid, (
                "quantify(prior=True) requires a previously completed quantify() call "
                "on this object to diff against; the first call on a Quantify object "
                "must run with prior=False"
            )

            prior_mp_to_transcripts = dict(self._mp_to_transcripts)
            prior_unassigned_mps = set(
                mp_count_pair.get_multipath_and_count()[0]
                for mp_count_pair in self._unassigned_mp_count_pairs
            )
            prior_transcript_id_to_component_id = dict(
                self._transcript_id_to_component_id
            )
            prior_component_id_to_gene_ids = dict(self._component_id_to_gene_ids)
            prior_frac_read_assignment = dict(
                self._transcript_to_fractional_read_assignment
            )
            prior_theta = (
                dict(self._transcript_id_to_theta) if prior_theta_was_valid else {}
            )

            # Transcript defines no __hash__/__eq__ (a set of them hashes by object
            # identity), which is exactly what "removed" must mean here: the filter
            # functions between calls (filter_transcripts_by_min_length,
            # filter_novel_isoforms_by_min_read_support,
            # prune_likely_degradation_products) return a filtered subset of the SAME
            # objects, never reconstructed ones.
            prior_transcripts = set()
            for gene_transcripts in self._gene_id_to_transcript_objs.values():
                prior_transcripts.update(gene_transcripts.values())
            removed_transcripts = prior_transcripts - set(transcripts)

            # The load-bearing refinement over a naive gene-level diff: a gene can lose
            # an isoform that had ZERO assigned multipaths in the prior call (routine
            # under filter_novel_isoforms_by_min_read_support, which removes isoforms
            # BECAUSE they had too little support). Such a removal contributes no entry
            # here, so its component is correctly left out of dirty_gene_ids below and
            # gets no rerun at all.
            affected_mps = {
                mp
                for mp, txs in prior_mp_to_transcripts.items()
                if any(t in removed_transcripts for t in txs)
            }

            # Cross-gene ripple is captured for free: if a removed isoform of gene G was
            # ambiguously shared with gene H's isoforms, the multipath expressing that
            # ambiguity was assigned to transcripts of both G and H, which is exactly
            # what _build_read_sharing_gene_components used to fuse them into one prior
            # component. So "every gene of every prior component touched by
            # affected_mps" already includes H; no separate cross-gene signal is needed.
            dirty_gene_ids = set()
            for mp in affected_mps:
                for t in prior_mp_to_transcripts[mp]:
                    component_id = prior_transcript_id_to_component_id.get(
                        t.get_transcript_id()
                    )
                    if component_id is not None:
                        dirty_gene_ids.update(
                            prior_component_id_to_gene_ids.get(component_id, ())
                        )

        # Every container below describes ONE quantification and is rebuilt by the
        # assignment steps in this call.  quantify() runs up to three times on one
        # object over a shrinking transcript set -- de novo calls it after
        # degradation pruning and again after isoform-fraction filtering -- so an
        # entry that survives describes transcripts this call does not contain.
        #
        # _mp_to_transcripts is the one that changes an answer.  Component
        # construction unions the genes of every retained entry, and the guard
        # there only skips genes absent from this call; a stale multipath bridging
        # two genes that both still have isoforms fuses them into one component
        # this call's reads no longer bridge.  It can only over-fuse, so theta is
        # normalized across genes that should not share a denominator.
        #
        # The gene indexes fuse nothing but keep filtered-out transcripts alive as
        # read-assignment candidates.  _unassigned_mp_count_pairs already reset
        # itself per call, which is the semantics the rest of these now match.
        self._path_node_id_to_gene_ids = defaultdict(set)
        self._gene_id_to_transcript_objs = defaultdict(dict)
        self._read_name_to_multipath = dict()
        self._mp_to_transcripts = dict()
        self._unassigned_mp_count_pairs = list()

        # Read after the call by consumers recomputing a per-read isoform split.
        # Cleared here rather than where they are filled so a call that raises
        # earlier answers empty: empty is a visible failure, stale is not.
        self._transcript_id_to_component_id = dict()
        self._component_id_to_gene_ids = dict()

        contig_acc = splice_graph.get_contig_acc()
        contig_strand = splice_graph.get_contig_strand()

        # State scoped to this call. The per-gene loops below accumulate into these, which
        # is intended within one quantify(); carrying them across calls is not. Discovery
        # quantifies several times over a changing transcript set, so without this a later
        # reader could pair multipaths from an earlier pass with this pass's theta, or read
        # a theta belonging to a transcript this run never quantified.
        #
        # The two gene indexes matter most, and least visibly: _assign_path_nodes_to_gene
        # only ever adds, so a transcript dropped between calls stays a candidate at
        # _get_all_genes_with_node_matches_to_simplepath and can still be handed fresh
        # multipaths to test compatibility against. The result is not a stale leftover but
        # a live assignment to an isoform this run does not have.
        #
        # Cleared here rather than in _assign_path_nodes_to_gene or
        # _assign_reads_to_transcripts, which the rescue path (LRAA:4596, LRAA.py:266) and
        # the tests call directly on throwaway probe objects.
        self._transcript_id_to_theta.clear()
        self._mp_to_transcripts.clear()
        self._unassigned_mp_count_pairs.clear()
        self._read_name_to_multipath.clear()
        self._path_node_id_to_gene_ids.clear()
        self._gene_id_to_transcript_objs.clear()
        self._gene_id_of_transcript_id.clear()

        # init transcript quant info. Skipped for a carried-forward transcript
        # (prior=True and its gene is not in dirty_gene_ids): init_quant_info() resets
        # multipaths_evidence_assigned / _multipaths_evidence_weights /
        # _read_counts_assigned to empty/None on the TRANSCRIPT OBJECT ITSELF, not on any
        # container this call rebuilds below, so calling it unconditionally would wipe
        # per-object state that a skipped (unaffected) component never repopulates.
        gene_to_transcripts = defaultdict(list)
        for transcript in transcripts:
            gene_id = transcript.get_gene_id()
            if dirty_gene_ids is None or gene_id in dirty_gene_ids:
                transcript.init_quant_info()
            gene_to_transcripts[gene_id].append(transcript)

        try:
            logger.info(
                f"[{contig_acc}{contig_strand}] have {len(gene_to_transcripts)} genes and {len(transcripts)} isoforms to quantify."
            )
        except Exception:
            logger.info(
                "have {} genes and {} isoforms to quantify.".format(
                    len(gene_to_transcripts), len(transcripts)
                )
            )

        # assign path nodes to gene
        # also assign gene_id to transcript objs
        self._assign_path_nodes_to_gene(transcripts)

        # touched_gene_ids accumulates any gene that a reprocessed multipath's fresh
        # assignment actually names, including a gene not itself in dirty_gene_ids: the
        # affected-component closure above is computed from PRIOR assignments alone, so
        # it cannot see a cross-gene match that only surfaces once a dirty gene's
        # dominant isoform is gone and a reprocessed read's compatibility cascade falls
        # through to a different gene entirely (still tested against the full, unscoped
        # current candidate pool -- see _assign_reads_to_transcripts). dirty_gene_ids |
        # touched_gene_ids is the true set of genes whose EM input changed this call.
        touched_gene_ids = set() if dirty_gene_ids is not None else None

        self._assign_reads_to_transcripts(
            splice_graph,
            mp_counter,
            dirty_gene_ids=dirty_gene_ids,
            prior_mp_to_transcripts=prior_mp_to_transcripts,
            prior_unassigned_mps=prior_unassigned_mps,
            touched_gene_ids=touched_gene_ids,
        )

        em_rerun_gene_ids = (
            (dirty_gene_ids | touched_gene_ids) if dirty_gene_ids is not None else None
        )

        # The EM unit is a read-sharing component of genes, not a single gene: a
        # read compatible with transcripts in two genes has to be apportioned by
        # one converged EM rather than handed to each gene by two independent
        # ones.  Reporting below stays strictly gene-scoped.
        gene_components = self._build_read_sharing_gene_components(gene_to_transcripts)

        num_multigene_components = sum(1 for x in gene_components if len(x) > 1)
        if num_multigene_components > 0:
            logger.info(
                "[%s%s] %d of %d quant component(s) hold more than one gene; "
                "each such component is quantified as one joint EM.",
                contig_acc,
                contig_strand,
                num_multigene_components,
                len(gene_components),
            )

        # Component identity, exposed because theta is normalized over a whole
        # component and not over a gene.  A consumer that renormalizes per gene
        # gives a read compatible with transcripts of two genes in one component
        # a split summing to 2, which is arithmetically plausible and silent.
        # Both maps were cleared at entry above.
        for component_gene_ids in gene_components:
            # Leftmost gene of the component, made canonical by the sort in
            # _build_read_sharing_gene_components.  Components partition the
            # genes, so this is unique; treat it as an opaque handle.
            component_id = component_gene_ids[0]
            self._component_id_to_gene_ids[component_id] = list(component_gene_ids)
            for gene_id in component_gene_ids:
                for transcript in gene_to_transcripts[gene_id]:
                    self._transcript_id_to_component_id[
                        transcript.get_transcript_id()
                    ] = component_id

        transcript_to_fractional_read_assignment = dict()

        num_components_carried_forward = 0
        num_transcripts_carried_forward = 0

        for component_gene_ids in gene_components:

            transcripts_list = list()
            for gene_id in component_gene_ids:
                transcripts_list.extend(gene_to_transcripts[gene_id])

            if em_rerun_gene_ids is not None and not (
                set(component_gene_ids) & em_rerun_gene_ids
            ):
                # Unaffected component: none of its genes lost a transcript with real
                # evidence, and none picked up new evidence from a reprocessed
                # multipath elsewhere (touched_gene_ids), so its transcripts were never
                # reset above and never touched by _assign_reads_to_transcripts either
                # -- their multipaths_evidence_assigned / _multipaths_evidence_weights /
                # _read_counts_assigned / isoform_fraction are already exactly what a
                # full rerun would produce. Only theta and the returned fractional
                # read-assignment map need republishing into this call's structures.
                num_components_carried_forward += 1
                num_transcripts_carried_forward += len(transcripts_list)
                for transcript in transcripts_list:
                    transcript_id = transcript.get_transcript_id()
                    # A transcript that was never assigned any multipath in any prior
                    # call (a "known" reference-seeded isoform with zero reads in this
                    # sample, kept regardless by filter_novel_isoforms_by_min_read_support's
                    # unconditional-retention branch for known isoforms) never received
                    # an entry here either -- _estimate_isoform_read_support only ever
                    # writes a key for a transcript EM/equal-assignment actually touches,
                    # true of every call including the very first non-prior one. Absence
                    # is therefore the correct, already-established state for such a
                    # transcript, not a sign the carried-forward assumption failed: a full
                    # rerun of this component would compute the same empty/zero result,
                    # since nothing about its multipath evidence changed. `.get(...)` with
                    # the same zero-support defaults the estimator itself would leave in
                    # place publishes that state instead of asserting a presence the prior
                    # call never guaranteed.
                    transcript_to_fractional_read_assignment[transcript_id] = (
                        prior_frac_read_assignment.get(transcript_id, {})
                    )
                    if self._run_EM:
                        self._transcript_id_to_theta[transcript_id] = prior_theta.get(
                            transcript_id, 0.0
                        )
                continue

            trans_coords = list()
            for transcript in transcripts_list:
                trans_coords.extend(transcript.get_coords())

            trans_coords = sorted(trans_coords)
            component_lend = trans_coords[0]
            component_rend = trans_coords[-1]

            # Single-gene components keep the original log line verbatim so an
            # ordinary run reads exactly as before; a joint EM is named as such,
            # with its member genes and combined span, because that is precisely
            # what someone chasing an unexpected number needs to see.
            if len(component_gene_ids) > 1:
                component_descr = "read-sharing component of {} genes {{{}}}".format(
                    len(component_gene_ids), ",".join(component_gene_ids)
                )
            else:
                component_descr = component_gene_ids[0]

            try:
                logger.info(
                    "[%s%s] quant estimates for isoforms of %s %s%s:%d-%d",
                    contig_acc,
                    contig_strand,
                    component_descr,
                    contig_acc,
                    contig_strand,
                    component_lend,
                    component_rend,
                )
            except Exception:
                logger.info(
                    "quant estimates for isoforms of %s %s%s:%d-%d",
                    component_descr,
                    contig_acc,
                    contig_strand,
                    component_lend,
                    component_rend,
                )

            # build a contig/strand prefix for downstream logs
            try:
                prefix_str = f"[{contig_acc}{contig_strand}] " if contig_acc and contig_strand else None
            except Exception:
                prefix_str = None

            # One joint EM over every transcript of every gene in the component.
            # _estimate_isoform_read_support() computes isoform fractions per
            # gene_id internally, so widening the EM does not widen them.
            #
            # Theta is a different matter: it is normalized within the EM unit, which is
            # now the component rather than the gene, so a consumer splitting a read by
            # theta must use a per-component denominator. StreamingQuant's table does.
            component_transcript_to_fractional_read_assignment = (
                self._estimate_isoform_read_support(
                    transcripts_list,
                    prefix_str=prefix_str,
                    # This loop is the one caller whose units are meant to aggregate: it
                    # resets the aggregate at entry and covers every EM unit of the run.
                    accumulate_theta=True,
                )
            )
            # copy over to the full data structure
            for transcript_id in component_transcript_to_fractional_read_assignment:
                transcript_to_fractional_read_assignment[transcript_id] = (
                    component_transcript_to_fractional_read_assignment[transcript_id]
                )

        if em_rerun_gene_ids is not None:
            logger.info(
                "[%s%s] incremental requant: carried forward %d/%d quant component(s) "
                "(%d/%d transcripts) unchanged from the prior quantify() call on this "
                "object",
                contig_acc,
                contig_strand,
                num_components_carried_forward,
                len(gene_components),
                num_transcripts_carried_forward,
                len(transcripts),
            )

        # Marked valid only here, after every EM unit has been accumulated. Set at entry it
        # would vouch for a partial aggregate if a unit raised; set anywhere else it would
        # vouch for one no single call produced.
        self._theta_valid = True

        # see documentation for _estimate_isoform_read_support() below

        # Only here: every path that reaches this point built the maps from this
        # call's components.
        self._component_identity_valid = True

        # Captured so a LATER quantify(prior=True) call on this object can carry
        # forward this call's fractional read-assignment map for a component it skips,
        # before this attribute is itself overwritten by that later call.
        self._transcript_to_fractional_read_assignment = (
            transcript_to_fractional_read_assignment
        )

        return transcript_to_fractional_read_assignment

    def _assign_path_nodes_to_gene(self, transcripts):

        for transcript in transcripts:

            simplepath = transcript._simplepath

            if simplepath is None:
                logger.warn(
                    "simplepath is not avaialble for transcript: {}".format(transcript)
                )
                continue

            # assert simplepath is not None, "Error, simplepath not set for transcript obj: {}".format(transcript)

            transcript_id = transcript.get_transcript_id()
            gene_id = transcript.get_gene_id()

            # Isoforms are unique per gene. Validated here, at indexing time, because this
            # is the one place every transcript is visited exactly once: the check is
            # O(transcripts) and catches a malformed annotation globally, whether or not the
            # two genes ever end up competing to anchor the same read.
            #
            # Downstream is too late and too narrow. candidate_isoforms_for_genes merges the
            # per-gene tables into one dict keyed by transcript id, so it keeps whichever
            # gene it visits last and drops the isoform from the other with no trace -- and
            # it would only notice at all on those paths where both genes happen to be
            # candidates, once per multipath, on the hot path.
            prior_gene_id = self._gene_id_of_transcript_id.setdefault(
                transcript_id, gene_id
            )
            if prior_gene_id != gene_id:
                raise RuntimeError(
                    "transcript {} is registered under two gene ids ({}, {}); isoforms "
                    "must be unique per gene, and merging them by transcript id later "
                    "would drop it from one gene silently".format(
                        transcript_id, prior_gene_id, gene_id
                    )
                )

            # Two distinct objects sharing an id under the SAME gene pass the check above,
            # since the gene matches. The store would then keep the last and drop the first,
            # while _path_node_id_to_gene_ids below has already been populated from both
            # objects' simplepaths -- so reads matching the discarded structure still anchor
            # to this gene and get tested against the survivor. Plausible assignments to the
            # wrong isoform, and nothing anywhere records that a second structure existed.
            existing = self._gene_id_to_transcript_objs[gene_id].get(transcript_id)
            if existing is not None and existing is not transcript:
                raise RuntimeError(
                    "two distinct transcript objects share id {} under gene {}; isoform "
                    "ids must be unique, and keeping either would silently discard the "
                    "other's structure".format(transcript_id, gene_id)
                )

            self._gene_id_to_transcript_objs[gene_id][transcript_id] = transcript

            for node_id in simplepath:
                if node_id != SPACER:
                    self._path_node_id_to_gene_ids[node_id].add(gene_id)

        return

    def _assign_reads_to_transcripts(
        self,
        splice_graph,
        mp_counter,
        fraction_read_align_overlap=None,
        dirty_gene_ids=None,
        prior_mp_to_transcripts=None,
        prior_unassigned_mps=None,
        touched_gene_ids=None,
    ):
        # dirty_gene_ids / prior_mp_to_transcripts / prior_unassigned_mps /
        # touched_gene_ids are set together, only by quantify(prior=True), and only for
        # calls 2/3 of run_transcript_assembly's three same-mp_counter draft-mode
        # quantify() calls. Every other caller (run_quant_only, both rescue probes,
        # direct test usage) leaves them None and gets exactly today's behavior: every
        # multipath in mp_counter is tested against the full compatibility cascade
        # below, unconditionally.
        #
        # When set, a multipath whose current candidate genes (top_genes, computed from
        # the FULL current transcript set exactly as below -- never scoped down to
        # dirty_gene_ids alone) do not intersect dirty_gene_ids is guaranteed to resolve
        # identically to the prior call: _assign_path_to_transcript tests each candidate
        # independently, so removing OTHER candidates can only ever let a later,
        # looser cascade level introduce a NEW winner for a multipath whose winning set
        # included one of them -- never change the outcome for a multipath whose entire
        # winning set is untouched. That multipath's prior result is carried forward
        # verbatim instead of re-run through the cascade.

        # FIRST statement, above the argument handling below.  This method writes
        # _mp_to_transcripts (:611), which is the input
        # _build_read_sharing_gene_components unions over -- so it mutates what
        # component identity is DERIVED FROM, and a map built before it no longer
        # describes the object's assignment state.
        #
        # Every caller today reaches it on a fresh object (pylib/LRAA.py:279,
        # LRAA:4596, both rescue probes) or from inside quantify() itself, so
        # nothing is broken now.  It is guarded anyway: "no caller reaches it with a
        # valid map" is a claim about callers, and it has already been wrong twice
        # on this pattern.  Publication happening in one place is not mutation
        # happening in one place.
        #
        # Guarding rather than passing the union input as an argument, which was the
        # alternative offered: that would make the derivation explicit without
        # removing the staleness, since the map is stored on self either way.
        self._component_identity_valid = False
        # Theta derives from the same write: EM's per-multipath input is built from
        # _mp_to_transcripts, so an estimate made before this call no longer describes the
        # object's assignment state either. Same claim-about-callers reasoning as above.
        self._theta_valid = False

        if fraction_read_align_overlap is None:
            fraction_read_align_overlap = LRAA_Globals.config[
                "fraction_read_align_overlap"
            ]

        assert (
            fraction_read_align_overlap >= 0 and fraction_read_align_overlap <= 1.0
        ), "Error, fraction_read_align_overlap must be between 0 and 1.0"
        self._unassigned_mp_count_pairs = list()

        try:
            ca = splice_graph.get_contig_acc()
            cs = splice_graph.get_contig_strand()
        except Exception:
            ca, cs = None, None

        try:
            if ca is not None and cs is not None:
                logger.info(f"[{ca}{cs}] # Assigning reads to transcripts")
            else:
                logger.info("# Assigning reads to transcripts")
        except Exception:
            logger.info("# Assigning reads to transcripts")

        local_debug = False

        if local_debug is True:
            LRAA_orig_setting = LRAA_Globals.DEBUG
            logging_orig_setting = logging.DEBUG if LRAA_Globals.DEBUG else logging.INFO
            LRAA_Globals.DEBUG = True
            logging.getLogger().setLevel(logging.DEBUG)

        # assign to gene based on majority voting of nodes.
        # TODO:// might want or need this to involve length and/or feature type weighted shared node voting

        mp_count_pairs = mp_counter.get_all_MultiPathCountPairs()

        num_mp_count_pairs = len(mp_count_pairs)
        try:
            if ca is not None and cs is not None:
                logger.info(f"[{ca}{cs}] - have {num_mp_count_pairs} mp_count_pairs")
            else:
                logger.info("- have {} mp_count_pairs".format(num_mp_count_pairs))
        except Exception:
            logger.info("- have {} mp_count_pairs".format(num_mp_count_pairs))

        # progress monitoring configuration
        show_progress = LRAA_Globals.config.get("show_progress_quant_assign", True)
        prefer_tqdm = LRAA_Globals.config.get("use_tqdm_progress", True)
        progress_every_n = LRAA_Globals.config.get("progress_update_every_n", 1000)
        progress_interval = LRAA_Globals.config.get(
            "progress_update_interval_sec", 5.0
        )
        start_time = time.time()
        last_progress_time = start_time

        # initialize tqdm if available and preferred
        tqdm = None
        pbar = None
        if show_progress and prefer_tqdm and num_mp_count_pairs > 0:
            try:
                import importlib

                _mod = importlib.import_module("tqdm")
                tqdm = getattr(_mod, "tqdm", None)
                if tqdm is not None:
                    pbar = tqdm(
                        total=num_mp_count_pairs,
                        desc="quant-assign",
                        unit="mp",
                        leave=False,
                        dynamic_ncols=True,
                    )
            except Exception:
                tqdm = None
                pbar = None

        # Read paths that match no gene's splice-graph nodes are not assignable and
        # are not offered to rescue, so their reads leave quantification without an
        # output row. Count them so the loss is visible.
        num_paths_unanchored = 0
        num_read_counts_unanchored = 0

        num_paths_total = 0
        num_read_counts_total = 0

        num_paths_anchored_to_gene = 0
        num_read_counts_anchored_to_gene = 0

        num_paths_assigned = 0
        num_read_counts_assigned = 0

        mp_seen = set()

        num_mp_count_pairs_processed = 0

        def _maybe_report_progress():
            nonlocal last_progress_time
            # if tqdm is active, let it handle progress display
            if pbar is not None:
                return
            if not show_progress or num_mp_count_pairs == 0:
                return
            now = time.time()
            should_by_count = (
                progress_every_n is not None
                and progress_every_n > 0
                and num_mp_count_pairs_processed % progress_every_n == 0
            )
            should_by_time = (
                progress_interval is not None
                and progress_interval > 0
                and now - last_progress_time >= progress_interval
            )
            if should_by_count or should_by_time:
                elapsed = now - start_time
                frac = num_mp_count_pairs_processed / num_mp_count_pairs
                rate = num_mp_count_pairs_processed / elapsed if elapsed > 0 else 0.0
                remaining = max(num_mp_count_pairs - num_mp_count_pairs_processed, 0)
                eta_sec = remaining / rate if rate > 0 else float("inf")
                eta_txt = (
                    "{:02.0f}m{:02.0f}s".format(eta_sec // 60, eta_sec % 60)
                    if eta_sec != float("inf")
                    else "inf"
                )
                msg = (
                    f"\r[quant-assign] {num_mp_count_pairs_processed}/{num_mp_count_pairs} "
                    f"({frac*100:5.1f}%) | {rate:6.1f}/s | ETA {eta_txt}    "
                )
                # write to stderr to avoid interfering with stdout data files
                try:
                    sys.stderr.write(msg)
                    sys.stderr.flush()
                except Exception:
                    # fall back to logger in case stderr is unavailable
                    try:
                        if ca is not None and cs is not None:
                            logger.info(f"[{ca}{cs}] {msg.strip()}")
                        else:
                            logger.info(msg.strip())
                    except Exception:
                        pass
                last_progress_time = now

        for mp_count_pair in mp_count_pairs:

            num_mp_count_pairs_processed += 1
            if pbar is not None:
                try:
                    pbar.update(1)
                except Exception:
                    pass
            else:
                _maybe_report_progress()

            mp, count = mp_count_pair.get_multipath_and_count()

            mp_id = mp.get_id()

            if mp_id in mp_seen:
                raise RuntimeError("multipath already evaluated - error. " + str(mp))
            mp_seen.add(mp_id)

            num_paths_total += 1
            num_read_counts_total += count

            sp = mp.get_simple_path()

            top_genes = self._get_all_genes_with_node_matches_to_simplepath(sp)

            if top_genes is None:
                num_paths_unanchored += 1
                num_read_counts_unanchored += count
                logger.log(LRAA_Globals.TRACE, "mp_count_pair unanchored: " + str(mp_count_pair))

                continue

            if dirty_gene_ids is not None and not (set(top_genes) & dirty_gene_ids):
                # Carry forward verbatim (see the note on the class of parameters this
                # gates, above): none of this multipath's current candidate genes lost
                # any evidence, so its resolution is guaranteed identical to a full
                # rerun's.
                num_paths_anchored_to_gene += 1
                num_read_counts_anchored_to_gene += count

                if mp in prior_mp_to_transcripts:
                    transcripts_assigned = prior_mp_to_transcripts[mp]
                    self._mp_to_transcripts[mp] = transcripts_assigned
                    num_paths_assigned += 1
                    num_read_counts_assigned += count
                else:
                    assert mp in prior_unassigned_mps, (
                        "multipath anchored to a gene but present in neither the prior "
                        "assignment nor the prior unassigned set; mp_counter must not "
                        "change between incremental quantify() calls on one object"
                    )
                    self._unassigned_mp_count_pairs.append(mp_count_pair)

                continue

            logger.log(LRAA_Globals.TRACE, 
                "mp_count_pair {} anchored to genes: {}".format(
                    mp_count_pair, top_genes
                )
            )
            num_paths_anchored_to_gene += 1
            num_read_counts_anchored_to_gene += count

            ## assign reads to transcripts
            gene_isoforms = self.candidate_isoforms_for_genes(top_genes)

            logger.log(LRAA_Globals.TRACE, 
                "mp_count_pair {} assigned to genes {} with isoforms to test for read assignment:\n\t{}".format(
                    mp,
                    top_genes,
                    "\n\t".join(
                        [
                            "{}\t{}".format(x.get_transcript_id(), x._simplepath)
                            for x in gene_isoforms
                        ]
                    ),
                )
            )

            transcripts_assigned = self.resolve_mp_to_transcripts(
                splice_graph, mp, gene_isoforms, fraction_read_align_overlap
            )

            if transcripts_assigned is None:
                logger.log(LRAA_Globals.TRACE, 
                    "mp_count_pair {} maps to gene but no isoform(transcript)".format(
                        mp_count_pair
                    )
                )
                self._unassigned_mp_count_pairs.append(mp_count_pair)
            else:
                logger.log(LRAA_Globals.TRACE, 
                    "mp_count_pair {} maps to transcripts:\n{}".format(
                        mp_count_pair,
                        "\n".join(
                            [
                                "{}\t{}".format(x.get_transcript_id(), x._simplepath)
                                for x in transcripts_assigned
                            ]
                        ),
                    )
                )

                self._mp_to_transcripts[mp] = transcripts_assigned

                transcript_read_weights = (
                    self._assign_read_weights_based_on_read_end_agreement(
                        splice_graph, mp, transcripts_assigned
                    )
                )

                for transcript in transcripts_assigned:
                    transcript_id = transcript.get_transcript_id()
                    mp_read_weight = transcript_read_weights[transcript_id]
                    # read_names = mp.get_read_names()
                    logger.log(LRAA_Globals.TRACE, 
                        "Assigning {} mp: {} read weights as: {}".format(
                            transcript.get_transcript_id(),
                            mp.toShortDescr(),
                            mp_read_weight,
                        )
                    )

                    # assign mp and weight to transcript
                    transcript.add_multipaths_evidence_assigned(mp)
                    transcript.set_multipaths_evidence_weights({mp: mp_read_weight})
                    if touched_gene_ids is not None:
                        touched_gene_ids.add(transcript.get_gene_id())

                num_paths_assigned += 1
                num_read_counts_assigned += count

        if num_paths_total == 0:
            num_paths_total = 1e-5  # make nonzero to avoid div-by-zero below

        if num_read_counts_total == 0:
            num_read_counts_total = 1e-5  # ditto above

        ## audit summary
        lines = [
            "num_paths_total: {}, num_read_counts_total: {}".format(
                num_paths_total, num_read_counts_total
            ),
            "\tnum_paths_anchored_to_gene: {} = {:.2f}%, num_read_counts_anchored_to_gene: {} = {:.2f}%\n".format(
                num_paths_anchored_to_gene,
                num_paths_anchored_to_gene / num_paths_total * 100,
                num_read_counts_anchored_to_gene,
                num_read_counts_anchored_to_gene / num_read_counts_total * 100,
            ),
            "\tnum_paths_assigned_to_trans: {} = {:.2f}%, num_read_counts_assigned_to_trans: {} = {:.2f}%\n".format(
                num_paths_assigned,
                num_paths_assigned / num_paths_total * 100,
                num_read_counts_assigned,
                num_read_counts_assigned / num_read_counts_total * 100,
            ),
            "\tnum_paths_unanchored: {} = {:.2f}%, num_read_counts_unanchored: {} = {:.2f}%\n".format(
                num_paths_unanchored,
                num_paths_unanchored / num_paths_total * 100,
                num_read_counts_unanchored,
                num_read_counts_unanchored / num_read_counts_total * 100,
            ),
        ]

        try:
            prefix = f"[{ca}{cs}] " if ca is not None and cs is not None else ""
        except Exception:
            prefix = ""

        audit_txt = "\n".join([prefix + x for x in lines])

        logger.log(LRAA_Globals.TRACE, audit_txt)
        logger.info(audit_txt)

        if num_read_counts_unanchored > 0:
            logger.warning(
                "%s%d read path(s) carrying %s reads (%.1f%% of reads here) matched no gene "
                "in the splice graph; those reads are excluded from quantification because "
                "no isoform exists at those loci",
                prefix,
                num_paths_unanchored,
                num_read_counts_unanchored,
                num_read_counts_unanchored / num_read_counts_total * 100,
            )

        # finish the progress display cleanly
        if pbar is not None:
            try:
                pbar.close()
            except Exception:
                pass
        elif show_progress and num_mp_count_pairs > 0:
            try:
                sys.stderr.write("\n")
                sys.stderr.flush()
            except Exception:
                pass

        if local_debug is True:
            LRAA_Globals.DEBUG = LRAA_orig_setting
            logging.getLogger().setLevel(logging_orig_setting)

        return

    def _build_read_sharing_gene_components(self, gene_to_transcripts):
        """Group gene_ids into components of genes that share at least one read.

        The EM apportions each read across the transcripts it is compatible with,
        so genes whose transcripts compete for the same read have to be solved in
        one joint EM.  Quantifying them one gene at a time hands the whole read to
        each gene independently, which a deleted post-hoc pass used to try to
        repair after the fact.  Overlapping annotation is enough to produce this,
        and is what does produce it in practice: an ordinary read compatible with
        one transcript of a readthrough gene model and one transcript of its
        constituent gene, e.g. PEDS1-UBE2V1 against UBE2V1.  No unusual alignment
        is involved -- on a chr20 measurement of that population the median
        aligned span was 1,325 bp with a median longest intron of zero.

        Genes are joined when one multipath is compatible with transcripts in both
        of them, read off the compatibility _assign_reads_to_transcripts already
        produced.  There is no second pass over the BAM and no recomputed
        compatibility, and genes sharing no read stay singletons, which is the
        overwhelming majority.

        Returns a list of lists of gene_ids.  Components are ordered by leftmost
        transcript coordinate then gene_id, and genes within a component likewise,
        so neither the EM order nor the transcript order within an EM depends on
        dict or set iteration order.
        """

        gene_id_to_lend = dict()
        for gene_id, transcripts_of_gene in gene_to_transcripts.items():
            gene_id_to_lend[gene_id] = min(
                transcript.get_coords()[0] for transcript in transcripts_of_gene
            )

        # union-find over gene_ids
        gene_id_to_parent = dict((gene_id, gene_id) for gene_id in gene_to_transcripts)

        def _find(gene_id):
            root = gene_id
            while gene_id_to_parent[root] != root:
                root = gene_id_to_parent[root]
            while gene_id_to_parent[gene_id] != root:
                gene_id_to_parent[gene_id], gene_id = root, gene_id_to_parent[gene_id]
            return root

        def _union(gene_id_a, gene_id_b):
            root_a, root_b = _find(gene_id_a), _find(gene_id_b)
            if root_a != root_b:
                gene_id_to_parent[root_b] = root_a

        for transcripts_assigned in self._mp_to_transcripts.values():
            anchor_gene_id = None
            for transcript in transcripts_assigned:
                gene_id = transcript.get_gene_id()
                if gene_id not in gene_id_to_parent:
                    # transcript held over from an earlier quantify() call on this
                    # object; not part of this quantification.
                    continue
                if anchor_gene_id is None:
                    anchor_gene_id = gene_id
                else:
                    _union(anchor_gene_id, gene_id)

        root_to_gene_ids = defaultdict(list)
        for gene_id in gene_id_to_parent:
            root_to_gene_ids[_find(gene_id)].append(gene_id)

        gene_components = list()
        for component_gene_ids in root_to_gene_ids.values():
            component_gene_ids.sort(
                key=lambda gene_id: (gene_id_to_lend[gene_id], gene_id)
            )
            gene_components.append(component_gene_ids)

        # leftmost gene of each component is now its first, so this orders
        # components by leftmost coordinate then gene_id.
        gene_components.sort(
            key=lambda component_gene_ids: (
                gene_id_to_lend[component_gene_ids[0]],
                component_gene_ids[0],
            )
        )

        return gene_components

    def _get_gene_with_best_node_matches_to_simplepath(self, simplepath):

        gene_ranker = defaultdict(int)

        for node in simplepath:
            if node != SPACER:
                if node in self._path_node_id_to_gene_ids:
                    gene_set = self._path_node_id_to_gene_ids[node]
                    for gene_id in gene_set:
                        gene_ranker[gene_id] += 1

        if len(gene_ranker) == 0:
            return None
        else:
            # (-count, gene_id) is a total order.  Ranking on the bare count was
            # a stable sort over dict insertion order, and that insertion order
            # comes from iterating _path_node_id_to_gene_ids[node], a set of
            # gene-id STRINGS whose iteration order is randomised per process by
            # PYTHONHASHSEED.  Equally-matching genes could therefore swap the
            # top slot between runs, and this function picks genes_ranked[0].
            genes_ranked = sorted(
                gene_ranker.keys(), key=lambda x: (-gene_ranker[x], x)
            )
            return genes_ranked[0]

    def _get_all_genes_with_node_matches_to_simplepath(self, simplepath):

        gene_ranker = defaultdict(int)

        for node in simplepath:
            if node != SPACER:
                if node in self._path_node_id_to_gene_ids:
                    gene_set = self._path_node_id_to_gene_ids[node]
                    for gene_id in gene_set:
                        gene_ranker[gene_id] += 1

        if len(gene_ranker) == 0:
            return None
        else:
            genes_ranked = sorted(
                gene_ranker.keys(), key=lambda x: (-gene_ranker[x], x)
            )
            return genes_ranked

    def candidate_isoforms_for_genes(self, top_genes):
        """The isoforms to test a path against, one per transcript id.

        Keyed by transcript id rather than accumulated into a list, which is what makes the
        result unique per transcript when the anchoring genes overlap. Downstream relies on
        that: a repeat would be tested twice and emitted as two tracking rows for one read
        and one isoform. Measured zero duplicate (read, transcript) pairs across 719k rows
        on ONT and PacBio chr20, which holds because of this dict and not by accident.

        Deliberately a plain merge with no validation. Merging by transcript id would be
        lossy if one transcript were registered under two gene ids, but that is checked once
        at indexing time in _assign_path_nodes_to_gene rather than here: this runs per
        multipath, and it could only ever notice a collision on the subset of paths where
        both of the offending genes happen to be candidates.

        A dict also fixes iteration order to first-insertion rather than object address, so
        the compatibility sequence does not vary between processes.
        """
        gene_isoforms_by_id = dict()
        for top_gene in top_genes:
            gene_isoforms_by_id.update(self._gene_id_to_transcript_objs[top_gene])
        return list(gene_isoforms_by_id.values())

    def resolve_mp_to_transcripts(
        self, splice_graph, mp, gene_isoforms, fraction_read_align_overlap
    ):
        """Which of a gene's isoforms this multipath is compatible with, or None.

        The compatibility cascade, tried most stringent first and stopping at the first
        test that matches anything. Extracted from _assign_reads_to_transcripts so that a
        streaming assignment pass resolving a path the first pass never saw runs exactly
        these tests in exactly this order. A second copy would agree on the day it was
        written and then drift, and the drift would surface as read assignments that differ
        between two modes claiming to compute the same thing.

        Order is load-bearing twice over: each step is a weaker test than the one above it,
        and the first non-None result wins, so moving a step changes which isoform a read
        lands on rather than merely how long the search takes.
        """
        # most stringent test - exact match including PolyA and TSS where present.
        transcripts_assigned = self._assign_path_to_transcript(
            splice_graph,
            mp,
            gene_isoforms,
            test_type="exact",
            fraction_read_align_overlap=fraction_read_align_overlap,
            trim_TSS_polyA=False,
            anchor_PolyA_TSS=True,
        )

        if transcripts_assigned is None:
            # keep TSS,PolyA allow inexact but compatible and read alignment coverage check.
            transcripts_assigned = self._assign_path_to_transcript(
                splice_graph,
                mp,
                gene_isoforms,
                test_type="COMPATIBLE_CONTAINED",
                fraction_read_align_overlap=fraction_read_align_overlap,
                trim_TSS_polyA=False,
                anchor_PolyA_TSS=True,
            )

        if transcripts_assigned is None:
            # keep TSS,PolyA allow inexact but compatible and read alignment coverage check.
            transcripts_assigned = self._assign_path_to_transcript(
                splice_graph,
                mp,
                gene_isoforms,
                test_type="INTRONS_CONTAINED",
                fraction_read_align_overlap=fraction_read_align_overlap,
                trim_TSS_polyA=False,
                anchor_PolyA_TSS=True,
            )

        if transcripts_assigned is None:
            # keep TSS,PolyA allow inexact but compatible and read alignment coverage check.
            transcripts_assigned = self._assign_path_to_transcript(
                splice_graph,
                mp,
                gene_isoforms,
                test_type="other",
                fraction_read_align_overlap=fraction_read_align_overlap,
                trim_TSS_polyA=False,
                anchor_PolyA_TSS=True,
            )
        if transcripts_assigned is None:
            # keep TSS and PolyA features but disable required anchoring of TSS/PolyA, allow inexact but compatible
            transcripts_assigned = self._assign_path_to_transcript(
                splice_graph,
                mp,
                gene_isoforms,
                test_type="other",
                fraction_read_align_overlap=fraction_read_align_overlap,
                trim_TSS_polyA=False,
                anchor_PolyA_TSS=False,
            )

        ##############################
        ## With TSS and PolyA trimming
        ##############################

        if transcripts_assigned is None:
            # TSS and polyA trimmed, and exact splice path matching required
            transcripts_assigned = self._assign_path_to_transcript(
                splice_graph,
                mp,
                gene_isoforms,
                test_type="exact",
                fraction_read_align_overlap=fraction_read_align_overlap,
                trim_TSS_polyA=True,
                anchor_PolyA_TSS=False,
            )

        if transcripts_assigned is None:
            # keep TSS,PolyA allow inexact but compatible and read alignment coverage check.
            transcripts_assigned = self._assign_path_to_transcript(
                splice_graph,
                mp,
                gene_isoforms,
                test_type="COMPATIBLE_CONTAINED",
                fraction_read_align_overlap=fraction_read_align_overlap,
                trim_TSS_polyA=True,
                anchor_PolyA_TSS=False,
            )

        if transcripts_assigned is None:
            # keep TSS,PolyA allow inexact but compatible and read alignment coverage check.
            transcripts_assigned = self._assign_path_to_transcript(
                splice_graph,
                mp,
                gene_isoforms,
                test_type="INTRONS_CONTAINED",
                fraction_read_align_overlap=fraction_read_align_overlap,
                trim_TSS_polyA=True,
                anchor_PolyA_TSS=False,
            )

        if transcripts_assigned is None:
            # compatibile allowed with read alignment coverage check
            transcripts_assigned = self._assign_path_to_transcript(
                splice_graph,
                mp,
                gene_isoforms,
                test_type="other",
                fraction_read_align_overlap=fraction_read_align_overlap,
                trim_TSS_polyA=True,
                anchor_PolyA_TSS=False,
            )

        if (
            transcripts_assigned is None
            and LRAA_Globals.config["aggressively_assign_reads"]
        ):
            # last resort, do majority voting
            transcripts_assigned = (
                self._assign_path_to_transcript_by_majority_voting(
                    splice_graph, mp, gene_isoforms
                )
            )

        return transcripts_assigned

    def _assign_path_to_transcript(
        self,
        splice_graph,
        mp,
        transcripts,
        test_type: str,  # choices: ["exact", "FSM", "other"]
        fraction_read_align_overlap,
        trim_TSS_polyA: bool,
        anchor_PolyA_TSS: bool,
    ):

        assert type(mp) == MultiPath.MultiPath
        # A sequence, not a set: the caller's order is now meaningful and must
        # be preserved.  Sorted defensively so the compatibility list this
        # builds is a function of transcript structure alone, whatever order a
        # future caller supplies.
        transcripts = sorted(transcripts, key=Transcript.Transcript.structural_sort_key)
        assert transcripts, "Error, no transcripts supplied"
        assert type(transcripts[0]) == Transcript.Transcript
        assert (
            fraction_read_align_overlap >= 0 and fraction_read_align_overlap <= 1.0
        ), "Error, fraction_read_align_overlap must be between 0 and 1.0"

        test_type_choices = ["exact", "FSM", "COMPATIBLE_CONTAINED", "INTRONS_CONTAINED", "other"]

        assert (
            test_type in test_type_choices
        ), "Error, not recognizing test_type {}".format(test_type)

        contig_strand = splice_graph.get_contig_strand()

        read_sp = mp.get_simple_path()
        mp_id = mp.get_id()

        if trim_TSS_polyA:
            read_sp, read_TSS_id, read_polyA_id = SPU.trim_TSS_and_PolyA(
                read_sp, contig_strand
            )

        # store read name to mp for later debugging.
        for read_name in mp.get_read_names():
            self._read_name_to_multipath[read_name] = mp

        def is_PolyA_or_TSS(simple_node):
            if re.match("^(TSS|POLYA):", simple_node):
                return True
            else:
                return False

        # Precompute read ordered introns and read span (lend, rend) for containment checks
        read_introns_ordered = [node for node in read_sp if re.match("^I:", node)]
        _trimmed_read_no_spacers = SPU.trim_terminal_spacers(read_sp.copy())
        read_span = (
            splice_graph.get_node_obj_via_id(_trimmed_read_no_spacers[0]).get_coords()[0],
            splice_graph.get_node_obj_via_id(_trimmed_read_no_spacers[-1]).get_coords()[1],
        )

        transcripts_compatible_with_read = list()

        logger.log(LRAA_Globals.TRACE, "** Assessing transcript compatibility for: {}".format(mp))

        for i, transcript in enumerate(transcripts):
            transcript_sp = transcript._simplepath

            transcript_id = transcript.get_transcript_id()
            mp_descr = mp.toShortDescr()

            logger.log(LRAA_Globals.TRACE, 
                "* evaluating transcript {} compatibility with mp: {}".format(
                    transcript_id, mp_descr
                )
            )

            assert transcript_sp is not None

            logger.log(LRAA_Globals.TRACE, 
                "[{} trim_TSS_polyA={} test_type={} anchor_PolyA_TSS={}] -evaluating [{}/{}] transcript: {} {}".format(
                    mp_descr,
                    trim_TSS_polyA,
                    test_type,
                    anchor_PolyA_TSS,
                    i + 1,
                    len(transcripts),
                    transcript.get_transcript_id(),
                    transcript_sp,
                )
            )

            if trim_TSS_polyA:
                transcript_sp, transcript_TSS_id, transcript_polyA_id = (
                    SPU.trim_TSS_and_PolyA(transcript_sp, contig_strand)
                )

            else:
                if anchor_PolyA_TSS:

                    #######################################################################################
                    ## Testing first and last positions of read and transcript, position matching required.
                    #######################################################################################

                    fail_msg = None

                    ##########################
                    ## testing first positions
                    ##########################

                    # read first position is TSS or PolyA but transcript lacks it.
                    if is_PolyA_or_TSS(read_sp[0]) and not is_PolyA_or_TSS(
                        transcript_sp[0]
                    ):
                        fail_msg = "read TSS or polyA pos[0] of {} inconsistent w/ transcript {}".format(
                            mp_descr, transcript_id
                        )

                    # both read and isoform have TSS or PolyA at first position, but they don't match.
                    elif (
                        is_PolyA_or_TSS(transcript_sp[0])
                        and is_PolyA_or_TSS(read_sp[0])
                        and transcript_sp[0] != read_sp[0]
                    ):
                        fail_msg = "read TSS or polyA pos[0] of {} inconsistent w/ transcript {}".format(
                            mp_descr, transcript_id
                        )

                    ############################################
                    ## test last position of read and transcript
                    ############################################

                    # read last position is TSS or PolyA, but transcript is not.
                    elif is_PolyA_or_TSS(read_sp[-1]) and not is_PolyA_or_TSS(
                        transcript_sp[-1]
                    ):
                        fail_msg = "read TSS or polyA pos[-1] of {} inconsistent w/ transcript {}".format(
                            mp_descr, transcript_id
                        )

                    # both read and isoform last position is TSS or PolyA, but don't match up.
                    elif (
                        is_PolyA_or_TSS(read_sp[-1])
                        and is_PolyA_or_TSS(transcript_sp[-1])
                        and transcript_sp[-1] != read_sp[-1]
                    ):
                        fail_msg = "read TSS or polyA pos[-1] of {} incosistent w/ transcript {}".format(
                            mp_descr, transcript_id
                        )

                    if fail_msg is not None:
                        logger.log(LRAA_Globals.TRACE, 
                            "[{} trim_TSS_polyA={} test_type={} anchor_PolyA_TSS={}] -evaluating [{}/{}] transcript: {} {}, FAIL MSG: {}".format(
                                mp_descr,
                                trim_TSS_polyA,
                                test_type,
                                anchor_PolyA_TSS,
                                i + 1,
                                len(transcripts),
                                transcript.get_transcript_id(),
                                transcript_sp,
                                fail_msg,
                            )
                        )
                        continue

            if test_type == "exact":

                ##################################################
                ## Test for exact match of splice paths end-to-end
                ##################################################

                if transcript_sp == read_sp:
                    logger.log(LRAA_Globals.TRACE, 
                        "{} [trim_TSS_polyA={} test_type={} anchor_PolyA_TSS={}]  Read {} IDENTICAL with transcript {}".format(
                            mp_descr,
                            trim_TSS_polyA,
                            test_type,
                            anchor_PolyA_TSS,
                            read_sp,
                            transcript_sp,
                        )
                    )
                    transcripts_compatible_with_read.append(transcript)
                else:
                    logger.log(LRAA_Globals.TRACE, 
                        "{} [trim_TSS_polyA={} test_type={} anchor_PolyA_TSS={}]  Read {} NOT_identical with transcript {}".format(
                            mp_descr,
                            trim_TSS_polyA,
                            test_type,
                            anchor_PolyA_TSS,
                            read_sp,
                            transcript_sp,
                        )
                    )

            elif test_type == "FSM":

                if (
                    SPU.simple_paths_have_identical_intron_representation(
                        read_sp, transcript_sp
                    )
                    and SPU.fraction_read_overlap(splice_graph, read_sp, transcript_sp)
                    >= fraction_read_align_overlap
                ):

                    logger.log(LRAA_Globals.TRACE, 
                        "{} [trim_TSS_polyA={} test_type={} anchor_PolyA_TSS={}]  Read {} FSM with transcript {}".format(
                            mp_descr,
                            trim_TSS_polyA,
                            test_type,
                            anchor_PolyA_TSS,
                            read_sp,
                            transcript_sp,
                        )
                    )
                    # print("Read {} compatible with transcript {}".format(read_sp, transcript_sp))
                    transcripts_compatible_with_read.append(transcript)

            elif test_type == "COMPATIBLE_CONTAINED":

                # check for transcript path fully containing the splice pattern of the read
                if (SPU.path_A_contains_path_B(transcript_sp, read_sp)):
                    logger.log(LRAA_Globals.TRACE, 
                        "{} [trim_TSS_polyA={} test_type={} anchor_PolyA_TSS={}]  Read {} COMPATIBLE and CONTAINED by transcript {}".format(
                            mp_descr,
                            trim_TSS_polyA,
                            test_type,
                            anchor_PolyA_TSS,
                            read_sp,
                            transcript_sp,
                        )
                    )
                    # print("Read {} compatible with transcript {}".format(read_sp, transcript_sp))
                    transcripts_compatible_with_read.append(transcript)

            elif test_type == "INTRONS_CONTAINED":

                # ordered intron match within read span (no extra transcript introns within span) + meets fraction read overlap criteria
                if (
                    SPU.read_introns_match_transcript_introns_overlapping_read_span(
                        splice_graph, read_sp, transcript_sp
                    )
                    and SPU.fraction_read_overlap(
                        splice_graph, read_sp, transcript_sp
                    )
                    >= fraction_read_align_overlap
                ):

                    logger.log(LRAA_Globals.TRACE, 
                        "{} [trim_TSS_polyA={} test_type={} anchor_PolyA_TSS={}]  Read {} COMPATIBLE (ordered introns within read span + overlap) with transcript {}".format(
                            mp_descr,
                            trim_TSS_polyA,
                            test_type,
                            anchor_PolyA_TSS,
                            read_sp,
                            transcript_sp,
                        )
                    )
                    transcripts_compatible_with_read.append(transcript)

            elif test_type == "other":

                ######################################################################################
                # Test for compatibilty, no gaps within region of overlap, and sufficient read overlap
                ######################################################################################

                # compatible and meets fraction read overlap criteria
                if (
                    SPU.are_overlapping_and_compatible_NO_gaps_in_overlap(
                        transcript_sp, read_sp
                    )
                    and SPU.fraction_read_overlap(splice_graph, read_sp, transcript_sp)
                    >= fraction_read_align_overlap
                ):

                    logger.log(LRAA_Globals.TRACE, 
                        "{} [trim_TSS_polyA={} test_type={} anchor_PolyA_TSS={}]  Read {} COMPATIBLE with transcript {}".format(
                            mp_descr,
                            trim_TSS_polyA,
                            test_type,
                            anchor_PolyA_TSS,
                            read_sp,
                            transcript_sp,
                        )
                    )
                    # print("Read {} compatible with transcript {}".format(read_sp, transcript_sp))
                    transcripts_compatible_with_read.append(transcript)

                else:
                    logger.log(LRAA_Globals.TRACE, 
                        "{} [trim_TSS_polyA={} test_type={} anchor_PolyA_TSS={}]  Read {} NOT_compatible with transcript {}".format(
                            mp_descr,
                            trim_TSS_polyA,
                            test_type,
                            anchor_PolyA_TSS,
                            read_sp,
                            transcript_sp,
                        )
                    )
            else:
                RuntimeError("not recognizing test type: " + test_type)

        if len(transcripts_compatible_with_read) == 0:
            logger.log(LRAA_Globals.TRACE, 
                "{} NO TRANSCRIPTS FOUND COMPATIBLE WITH READ.".format(mp_descr)
            )
            return None
        else:
            logger.log(LRAA_Globals.TRACE, 
                "{} FOUND COMPATIBLE WITH\n{}".format(
                    mp_descr,
                    "\n".join([str(x) for x in transcripts_compatible_with_read]),
                )
            )
            return transcripts_compatible_with_read

    def _assign_path_to_transcript_by_majority_voting(
        self, splice_graph, mp, transcripts
    ):

        assert type(mp) == MultiPath.MultiPath
        transcripts = sorted(transcripts, key=Transcript.Transcript.structural_sort_key)
        assert transcripts, "Error, no transcripts supplied"
        assert type(transcripts[0]) == Transcript.Transcript

        contig_strand = splice_graph.get_contig_strand()

        read_sp = mp.get_simple_path()

        ## For majority voting, let's trim TSS and polyA so it doesn't contribute to the scoring.
        # read_sp, read_TSS_id, read_polyA_id = SPU.trim_TSS_and_PolyA(
        #    read_sp, contig_strand
        # )

        # store read name to mp for later debugging.
        for read_name in mp.get_read_names():
            self._read_name_to_multipath[read_name] = mp

        scored_transcripts = list()

        for transcript in transcripts:
            transcript_sp = transcript._simplepath

            shared_simple_nodes = [
                simple_node for simple_node in read_sp if simple_node in transcript_sp
            ]

            if len(shared_simple_nodes) > 0:
                scored_transcripts.append([len(shared_simple_nodes), transcript])

        if len(scored_transcripts) > 0:
            scored_transcripts = sorted(
                scored_transcripts, key=lambda x: x[0], reverse=True
            )
            logger.debug(
                "Majority Voting: Candidate order for {} is:\n{} ".format(
                    mp.toShortDescr(),
                    "\n".join(
                        [
                            "score:{}\t{}".format(str(x[0]), str(x[1]))
                            for x in scored_transcripts
                        ]
                    ),
                )
            )

            top_transcript_score_pair = scored_transcripts.pop(0)
            top_transcript_score, top_transcript = top_transcript_score_pair
            top_transcripts = [top_transcript]
            # capture ties
            for alt_top_transcript in scored_transcripts:
                if alt_top_transcript[0] == top_transcript_score:
                    top_transcripts.append(alt_top_transcript[1])

            logger.debug(
                "Majority Voting CHOOSING TOP CANDIDATE for {} as: {}".format(
                    mp.toShortDescr(), str(top_transcripts)
                )
            )
            return top_transcripts

        else:
            return None

    def _assign_read_weights_based_on_read_end_agreement(
        self, splice_graph, mp, transcripts_assigned
    ):

        mp_sp = mp.get_simple_path()

        # Which coordinate of a simple path is the read's 3' end depends on the strand:
        # paths are ordered by genomic coordinate, so 3' is 'rend' on '+' and 'lend' on
        # '-'. Choosing the wrong one measures the 5' end instead, and the weights it
        # produces still sum to 1 and look entirely ordinary -- the whole weighting is
        # reversed with nothing in the output saying so.
        #
        # Validated rather than defaulted, for a state that should be unreachable.
        # get_contig_strand is a plain attribute read (Splice_graph.py:120-121) and
        # cannot raise, so the try/except that used to stand here was dead code; but the
        # attribute it returns defaults to None (Splice_graph.py:62) and is assigned only
        # by build_splice_graph_for_contig (Splice_graph.py:289). Every production caller
        # is downstream of that builder and it is only ever handed "+" or "-": LRAA:2572
        # iterates exactly those two, and every strand below it -- the job dict at
        # LRAA:2600, CpuBudget.WorkUnit.contig_strand -- is copied from that loop. What
        # the guard covers is a Splice_graph constructed but never built, or a stand-in
        # for one: those yield None, and a bare ternary on None picks 'lend', the
        # MINUS-strand key, on a plus-strand contig. There is no strand-agnostic answer
        # to "which end is 3'", so there is nothing safe to default to and refusing is
        # the only correct response to a strand this code does not recognize.
        contig_strand = splice_graph.get_contig_strand()
        if contig_strand not in ("+", "-"):
            raise RuntimeError(
                "cannot weight reads by 3'-end agreement on contig {!r}: its splice "
                "graph reports contig_strand {!r}, and only '+' or '-' says which end of "
                "a simple path is the 3' end. Assuming one would weight by the 5' end "
                "wherever the assumption is wrong, silently reversing every ambiguous "
                "read's apportionment.".format(
                    splice_graph.get_contig_acc(), contig_strand
                )
            )
        three_prime_end_key = "rend" if contig_strand == "+" else "lend"

        # Weight only by agreement of the read's 3' end with the transcript's 3' end.
        # The previous behavior summed the 5' and 3' distances; only the 3' distance is
        # used now. WHICH coordinate that is is three_prime_end_key above -- 'rend' on
        # the plus strand, 'lend' on the minus -- so calling it "rend" here, or summing
        # it into anything, would misdescribe the code on half the genome.
        transcript_id_to_three_prime_dist = dict()
        sum_dists = 0
        for transcript in transcripts_assigned:
            transcript_id = transcript.get_transcript_id()
            transcript_sp = transcript.get_simple_path()
            three_prime_dist = self._get_simple_path_dist_to_termini(
                splice_graph, mp_sp, transcript_sp, three_prime_end_key
            )
            transcript_id_to_three_prime_dist[transcript_id] = three_prime_dist
            sum_dists += three_prime_dist

        # determine relative weightings
        # Pseudocount sized to the alt-PolyA aggregation window: sub-window distance
        # differences should not drive any transcript's weight to zero.
        transcript_id_to_mp_weights = dict()
        sum_weights = 0.0
        num_transcripts_assigned = len(transcripts_assigned)
        end_dist_pseudocount = LRAA_Globals.config["max_dist_between_alt_polyA_sites"]
        adj_sum_dists = sum_dists + num_transcripts_assigned * end_dist_pseudocount
        for transcript in transcripts_assigned:
            transcript_id = transcript.get_transcript_id()
            dist = transcript_id_to_three_prime_dist[transcript_id]
            logger.log(LRAA_Globals.TRACE, 
                "transcript {} has three_prime_dist: {} and total_sum_dists_all_trans: {}".format(
                    transcript_id, dist, sum_dists
                )
            )
            weight = (
                1.0 - (dist + end_dist_pseudocount) / adj_sum_dists
                if adj_sum_dists > 0
                else 1.0
            )
            transcript_id_to_mp_weights[transcript_id] = weight
            sum_weights += weight

        # renormalize weights
        for transcript, weight in transcript_id_to_mp_weights.items():
            transcript_id_to_mp_weights[transcript] = (
                weight / sum_weights
                if sum_weights > 0
                else 1 / num_transcripts_assigned
            )

        return transcript_id_to_mp_weights

    def _get_simple_path_dist_to_termini(
        self, splice_graph, source_sp, target_sp, from_which_end
    ):

        assert from_which_end in (
            "lend",
            "rend",
        ), "from_which_end must be 'lend' or 'rend'"

        if from_which_end == "rend":
            # reverse it so we can walk from left instead of from right.
            target_sp = list(reversed(target_sp))

        matching_node_idx = None
        for idx, node_id in enumerate(target_sp):
            if node_id in source_sp:
                matching_node_idx = idx
                break

        assert (
            matching_node_idx is not None
        ), "Error, cannot find matching node in target path {} from source path {}".format(
            target_sp, source_sp
        )

        dist = 0
        for node_id in target_sp[0:matching_node_idx]:
            node = splice_graph.get_node_obj_via_id(node_id)
            # isinstance, not an exact type test: the sum is "exonic bases between the
            # transcript's 3' terminus and the first node the read shares", and an Exon
            # subclass is still exonic. An exact comparison would skip one, shorten every
            # distance it appears in and so change the weights, with no error anywhere.
            # No subclass of Exon exists in the tree today (GenomeFeature.py:147 has none),
            # so this is latent rather than live -- and latent is exactly how it would
            # stay until the day someone adds one.
            if isinstance(node, Exon):
                dist += node.get_feature_length()

        return dist

    def _estimate_isoform_read_support(
        self, transcripts, prefix_str=None, accumulate_theta=False
    ):
        """

        Given the reads assigned to the transcript (accessed with transcript.get_read_names() )
            Read counts are assigned to transcripts taking into account multiple read mappings
            Without EM (run_EM is False), read counts are equally divided among the isoforms they're assigned.
            With EM, they're assigned fractionally according to inferred isoform expression levels in EM cycles.

            Final read counts and isoform fraction values are stored in the transcript objects themselves, and accessed as:
                transcript.get_read_counts_assigned() and transcript.get_isoform_fraction()

        returns transcript_to_fractional_read_assignment
             with structure [transcript_id][read_name] = frac_read_assigned

        """

        # FIRST statement, unconditionally. This method is also a public entry point in
        # practice: run_quant_only completes quantify() and returns its Quantify, and later
        # callers drive this estimator directly -- TranscriptFiltering's isoform-fraction
        # filtering and LRAA's post-assembly filtering step -- over a transcript set that
        # may have been filtered since. Such a call updates theta and the assignments while
        # the component map still describes the set quantify() saw, so a consumer pairing
        # the two gets this run's theta against an earlier grouping. Publishing the map only
        # from quantify() does not prevent that; an already-valid map simply stays
        # serveable.
        #
        # Unconditional is safe: quantify() invalidates at its own entry and marks valid
        # only at its successful exit, so the calls it makes here are already invalid and
        # nothing it does is undone.
        self._component_identity_valid = False

        if not accumulate_theta:
            # Theta is invalidated at ENTRY too, before any logging or EM, but only on this
            # branch.
            #
            # A caller that is not publishing is about to run EM over its own transcript
            # set, so whatever the aggregate holds already describes something else. Doing
            # it after EM returns -- as this first did -- leaves the old theta valid and
            # serveable if EM raises, which is the same failed-call hole as inheriting
            # validity across quantify() calls, one level down.
            #
            # Never on the accumulate branch: quantify() calls this once per EM unit and the
            # units must add up, so clearing here would leave only the last one.
            self._transcript_id_to_theta.clear()
            self._theta_valid = False

        try:
            if prefix_str:
                logger.info(
                    f"{prefix_str}-estimating isoform read support for {len(transcripts)} transcripts."
                )
            else:
                logger.info(
                    "-estimating isoform read support for {} transcripts.".format(
                        len(transcripts)
                    )
                )
        except Exception:
            logger.info(
                "-estimating isoform read support for {} transcripts.".format(
                    len(transcripts)
                )
            )

        start_time = time.time()

        transcript_to_expr_val = defaultdict(float)
        transcript_to_fractional_mp_assignment = defaultdict(dict)
        transcript_to_read_count = defaultdict(float)

        if self._run_EM:

            (
                transcript_to_expr_val,
                transcript_to_fractional_mp_assignment,
                transcript_to_read_count,
            ) = EM.run_EM(transcripts, self._max_EM_iterations, prefix_str=prefix_str)

            # Published into the object's aggregate only when a caller asked for it.
            #
            # This estimator has two kinds of caller. quantify() drives it once per EM unit
            # and wants the units to accumulate, so the aggregate describes the whole run;
            # it resets that aggregate at its own entry and passes accumulate_theta=True.
            # TranscriptFiltering and LRAA's post-filter report drive it DIRECTLY, in a loop,
            # on a Quantify object that never enters quantify() -- so no reset ever runs for
            # them, and an unconditional update here would leave theta accumulating across
            # filtering rounds. Nothing reads it off those objects today, which is the only
            # reason that is latent rather than wrong.
            #
            # Clearing at this function's entry instead would be worse: quantify() calls it
            # per unit, so the aggregate would retain only the last one and every streaming
            # split outside that unit would silently lose its abundances.
            if accumulate_theta:
                # The non-publishing case is handled at entry instead, so it holds even when
                # EM raises. Two sites doing it would be two places to keep in step.
                self._transcript_id_to_theta.update(transcript_to_expr_val)

        else:
            # simple equal fractional assignment of reads to compatible transcripts

            # first populate read_name to list of transcripts compatible with read
            all_mps = set()
            mp_to_transcripts = defaultdict(set)
            for transcript in transcripts:
                mps = transcript.get_multipaths_evidence_assigned()
                for mp in mps:
                    mp_to_transcripts[mp].add((transcript))
                    all_mps.add(mp)

            # get total weighted support (equals the read count for an unnormalized bam)
            total_mapped_reads = 0
            for mp in all_mps:
                total_mapped_reads += mp.get_read_weight()

            for transcript in transcripts:
                transcript_read_count_total = 0
                transcript_id = transcript.get_transcript_id()

                mps = transcript.get_multipaths_evidence_assigned()
                for mp in mps:

                    frac_mp_assignment = 0
                    all_transcripts_with_mp = mp_to_transcripts[mp]

                    num_transcripts_with_mp = len(all_transcripts_with_mp)

                    # split read equally across all copatible reads.

                    frac_mp_assignment = (
                        1 / num_transcripts_with_mp
                        if num_transcripts_with_mp > 0
                        else 0
                    )

                    mp_support_weight = mp.get_read_weight()

                    transcript_read_count_total += (
                        frac_mp_assignment * mp_support_weight
                    )
                    transcript_to_fractional_mp_assignment[transcript_id][
                        mp
                    ] = frac_mp_assignment

                transcript_to_read_count[transcript_id] = transcript_read_count_total
                transcript_to_expr_val[transcript_id] = (
                    transcript_read_count_total / total_mapped_reads
                    if total_mapped_reads > 0
                    else 0
                )
                logger.debug(
                    f"-assigning transcript {transcript_id} read count: {transcript_read_count_total} and expr val {transcript_read_count_total}/{total_mapped_reads} = {transcript_to_expr_val[transcript_id]}"
                )

        ## assign final read counts to each transcript object.
        # The transcripts handed here are a read-sharing component of genes, which
        # is the EM unit but is NOT the reporting unit.  isoform_fraction is a
        # transcript's share of its OWN gene, so the regrouping by gene_id below is
        # load-bearing rather than incidental bookkeeping: it is what keeps the
        # fraction gene-scoped while the EM that produced the counts was not.
        gene_to_transcripts = defaultdict(list)
        for transcript in transcripts:
            transcript_id = transcript.get_transcript_id()
            transcript_read_count = transcript_to_read_count[transcript_id]
            transcript.set_read_counts_assigned(transcript_read_count)
            gene_id = transcript.get_gene_id()
            gene_to_transcripts[gene_id].append(transcript)

        ## isoform isoform fraction
        for gene_id in gene_to_transcripts:
            transcripts_of_gene = gene_to_transcripts[gene_id]

            # evaluate isoform fraction
            sum_gene_reads = 0
            for transcript_of_gene in transcripts_of_gene:
                transcript_read_count = transcript_of_gene.get_read_counts_assigned()
                sum_gene_reads += transcript_read_count

            logger.debug(
                "gene_id {} has total reads: {}".format(gene_id, sum_gene_reads)
            )

            for transcript_of_gene in transcripts_of_gene:
                transcript_id = transcript_of_gene.get_transcript_id()
                transcript_read_count = transcript_of_gene.get_read_counts_assigned()
                isoform_frac = (
                    transcript_read_count / sum_gene_reads if sum_gene_reads > 0 else 0
                )
                logger.debug(
                    "\ttranscript_id {} has {} reads = {} isoform fraction of {}".format(
                        transcript_id, transcript_read_count, isoform_frac, gene_id
                    )
                )
                transcript_of_gene.set_isoform_fraction(isoform_frac)

        end_time = time.time()

        try:
            if prefix_str:
                logger.info(
                    f"{prefix_str}Time for quant of {len(transcripts)} transcripts = {(end_time - start_time) / 60:.2f} minutes"
                )
            else:
                logger.info(
                    "Time for quant of {} transcripts = {:.2f} minutes".format(
                        len(transcripts), (end_time - start_time) / 60
                    )
                )
        except Exception:
            logger.info(
                "Time for quant of {} transcripts = {:.2f} minutes".format(
                    len(transcripts), (end_time - start_time) / 60
                )
            )

        return transcript_to_fractional_mp_assignment

    def get_mp_to_transcripts(self):
        """Snapshot of this call's multipath -> compatible transcripts.

        A copy, matching the other accessors here. The live dict is reset at quantify()
        entry, so a caller that held the container itself -- a streaming pass builds its
        lookup table from this -- would find it emptied in place by the next quantify() on
        the same object, and produce a complete, empty, entirely plausible table rather than
        an error. The copy is shallow, which is enough: a later call rebinds the transcript
        lists rather than mutating them.
        """
        return dict(self._mp_to_transcripts)

    def em_was_run(self):
        """Whether theta comes from EM, for callers that must not infer it from emptiness.

        An empty theta is ambiguous on its own: it means either run_EM=False, or EM ran and
        the state was reset afterwards. A consumer that guesses from the dict silently takes
        the equal-split path in the second case, which is a wrong answer that looks like a
        legitimate no-EM run.
        """
        return bool(self._run_EM)

    def get_transcript_id_to_theta(self):
        """EM's converged abundance estimate per transcript, normalized within the
        read-sharing COMPONENT of genes that EM ran on -- not within a gene.

        Pair it with get_transcript_id_to_component_id(): a consumer that renormalizes
        theta per gene gives a read compatible with isoforms of two genes in one
        component a split summing to 2.

        Empty when run_EM is False. Use this, never the reported isoform_fraction: the
        M-step's alpha regularization enters theta but not the returned counts the fraction
        is derived from.
        """
        if not self._theta_valid:
            raise RuntimeError(
                "no valid EM theta on this Quantify object: it has not completed a "
                "quantify() call, or a direct _estimate_isoform_read_support call has since "
                "invalidated the aggregate. Returning an empty dict here would be read as "
                "'no EM ran', which is a legitimate state this is not."
            )
        return dict(self._transcript_id_to_theta)

    def get_unassigned_mp_count_pairs(self):
        return list(self._unassigned_mp_count_pairs)

    def _assert_component_identity_valid(self):
        if not self._component_identity_valid:
            raise RuntimeError(
                "component identity is not available: quantify() has not completed "
                "on this object. Returning an empty mapping instead would be read as "
                "'no components', and a consumer renormalizing per gene on that "
                "basis inflates any read compatible with two genes."
            )

    def get_transcript_id_to_component_id(self):
        """transcript_id -> opaque id of the read-sharing component holding it.

        The EM unit is a component of genes joined by shared reads, so theta is
        normalized over a component and not over a gene.  A consumer computing a
        per-read isoform split must renormalize over a component's transcripts;
        renormalizing over a gene's gives a read spanning two genes of one
        component a split summing to 2.

        Every quantified transcript appears, singletons included.  Rebuilt by each
        quantify() call, so it never carries an entry from a previous call.

        Raises before the first call and after a failed one, rather than returning
        an empty mapping a caller could mistake for a real answer.
        """
        self._assert_component_identity_valid()
        return dict(self._transcript_id_to_component_id)

    def get_component_id_to_gene_ids(self):
        """component_id -> the gene_ids it holds, ordered leftmost gene first."""
        self._assert_component_identity_valid()
        return dict(
            (component_id, list(gene_ids))
            for component_id, gene_ids in self._component_id_to_gene_ids.items()
        )

    def get_unassigned_read_names(self):
        read_names = set()
        for mp_count_pair in self._unassigned_mp_count_pairs:
            try:
                mp, _ = mp_count_pair.get_multipath_and_count()
                read_names.update(mp.get_read_names())
            except Exception:
                continue
        return read_names

    def dump_mp_to_transcripts_to_file(self, output_filename, contig_acc, strand):

        logger.debug(
            "Writing mp to read and transcript assignment files for {} {}".format(
                contig_acc, strand
            )
        )

        with open(output_filename, "at") as ofh_mp:
            with open(output_filename + ".abridged", "at") as ofh_mp_abridged:

                mp_to_transcripts = self.get_mp_to_transcripts()
                for mp, transcripts in mp_to_transcripts.items():
                    read_names = mp.get_read_names()
                    print(
                        "\t".join(
                            [
                                contig_acc,
                                strand,
                                mp.get_id() + ":" + str(mp.get_simple_path()),
                                str(len(transcripts)),
                                ";".join([x.get_transcript_id() for x in transcripts]),
                                str(len(read_names)),
                            ]
                        ),
                        file=ofh_mp_abridged,
                    )

                    print(
                        "\t".join(
                            [
                                contig_acc,
                                strand,
                                mp.get_id() + ":" + str(mp.get_simple_path()),
                                str(len(transcripts)),
                                ";".join([x.get_transcript_id() for x in transcripts]),
                                str(len(read_names)),
                                ";".join(list(read_names)),
                            ]
                        ),
                        file=ofh_mp,
                    )

        return

    def report_quant_results(
        self,
        transcripts,
        transcript_to_fractional_mp_assignment,
        ofh_quant_vals,
        ofh_read_tracking,
        splice_compatible_containments=None,
        splice_compatible_contained_by=None,
    ):

        ## generate final report.

        ## sort descendingly by read support
        transcripts = sorted(
            transcripts,
            key=lambda x: (x.get_read_counts_assigned(), x.get_transcript_id()),
            reverse=True,
        )

        # Reads that can only be assigned to ONE isoform of their gene. This is the
        # same definition the filter uses, and it replaces unique_read_report_min_frac:
        # EM.run_EM writes an mp_assignments entry for every structurally compatible
        # transcript, so membership in more than one map means the read could have gone
        # elsewhere. The old test asked whether EM had concentrated a read's mass, and
        # a read compatible with two isoforms still reaches 1.0 whenever the competitor
        # holds zero mass under the current theta -- so it could report as unique a read
        # that another isoform could equally have claimed.
        n_compat_mp = defaultdict(int)
        for _mp_to_frac in transcript_to_fractional_mp_assignment.values():
            for _mp in _mp_to_frac:
                n_compat_mp[_mp] += 1

        # first, get sum of reads per gene
        gene_to_read_count = defaultdict(int)
        total_reported_read_count = 0
        for transcript in transcripts:
            gene_id = transcript.get_gene_id()
            counts = transcript.get_read_counts_assigned()
            gene_to_read_count[gene_id] += counts
            total_reported_read_count += counts

        for transcript in transcripts:
            transcript_id = transcript.get_transcript_id()
            num_exons = transcript.get_num_exon_segments()
            transcript_splice_hash_code = (
                Util_funcs.get_hash_code(transcript.get_introns_string())
                if num_exons > 1
                else transcript_id
            )
            gene_id = transcript.get_gene_id()
            output_gene_id = transcript.get_output_gene_id()
            counts = transcript.get_read_counts_assigned()
            isoform_frac = transcript.get_isoform_fraction()

            multipaths = transcript.get_multipaths_evidence_assigned()

            tpm = (
                counts / total_reported_read_count * 1e6
                if total_reported_read_count > 0
                else 0
            )
            rpm_total_reads = transcript.get_TPM()

            num_uniquely_assigned_reads = 0
            num_uniq_FSM_reads = 0
            # Whether ANY assigned read reproduces the chain, exclusivity aside.
            # uniq_FSM_reads answers a stricter question and cannot distinguish "no read
            # traverses this chain" from "reads do, but each also fits another model",
            # which are different facts about an isoform: the first says the model was
            # assembled from partial reads, the second that it competes for whole ones.
            has_FSM_read = False
            transcript_intron_chain = Util_funcs.intron_chain_from_simple_path(
                transcript.get_simple_path()
            )

            for mp in multipaths:
                frac_read_assigned = transcript_to_fractional_mp_assignment[
                    transcript_id
                ][mp]

                mp_id = mp.get_id()

                # Both are properties of the (multipath, isoform) pair, not of the
                # read, so they are computed once here and reused for every read row
                # this multipath contributes.
                mp_is_unique = n_compat_mp[mp] == 1
                mp_is_FSM = bool(transcript_intron_chain) and (
                    Util_funcs.intron_chain_from_simple_path(mp.get_simple_path())
                    == transcript_intron_chain
                )

                # Set per read below, not here: a transcript's own defining multipath is
                # registered as its evidence and reproduces its chain trivially while
                # carrying no read names, so flagging at the multipath would report a
                # full-length read for an isoform no read reached.

                # get_read_names() returns a set of str, whose iteration order
                # is randomised per process by PYTHONHASHSEED.  These become one
                # output row each, so unsorted it reorders quant.tracking.
                for readname in sorted(mp.get_read_names()):

                    tracking_report_info = [
                        output_gene_id,
                        transcript_id,
                        transcript_splice_hash_code,
                        f"{num_exons}",
                        mp_id,
                        readname,
                        "{:.6f}".format(frac_read_assigned),
                    ]

                    read_weight = (
                        transcript.get_multipath_weight(mp)
                        if LRAA_Globals.config["weight_reads_by_3prime_agreement"]
                        else 1.0
                    )
                    tracking_report_info.append("{:.6f}".format(read_weight))
                    tracking_report_info.append("1" if mp_is_unique else "0")
                    tracking_report_info.append("1" if mp_is_FSM else "0")

                    # Always emit read tracking rows for robustness; downstream annotator filters/consumes as needed
                    print("\t".join(tracking_report_info), file=ofh_read_tracking)

                    if mp_is_FSM:
                        has_FSM_read = True

                    if mp_is_unique:
                        num_uniquely_assigned_reads += 1
                        if mp_is_FSM:
                            num_uniq_FSM_reads += 1

            gene_read_count = gene_to_read_count[gene_id]
            unique_gene_read_fraction = (
                num_uniquely_assigned_reads / gene_read_count
                if gene_read_count > 0
                else 0
            )

            report_vals = [
                output_gene_id,
                transcript_id,
                f"{num_uniquely_assigned_reads}",
                f"{counts:.1f}",
                f"{isoform_frac:.3f}",
                f"{unique_gene_read_fraction:0.3f}",
                f"{tpm:.3f}",
                transcript.get_exons_string(),
                (transcript.get_introns_string() if num_exons > 1 else ""),
                transcript_splice_hash_code,
            ]

            if splice_compatible_containments is not None:
                # These are sets of transcript ids; emit them sorted so the report is
                # reproducible between runs rather than following set iteration order.
                # Shared with StreamingQuant.write_expr so the two format identically.
                report_vals.append(
                    Util_funcs.format_splice_compatible_id_set(
                        splice_compatible_containments, transcript_id
                    )
                )
                report_vals.append(
                    Util_funcs.format_splice_compatible_id_set(
                        splice_compatible_contained_by, transcript_id
                    )
                )

            report_vals.append(f"{rpm_total_reads:.3f}")
            report_vals.append(f"{num_uniq_FSM_reads}")
            report_vals.append("1" if has_FSM_read else "0")

            report_txt = "\t".join(report_vals)

            logger.debug(report_txt)
            print(report_txt, file=ofh_quant_vals)

            """
            if (DEBUG):
                print("transcript_id\t{}\n{}".format(transcript_id, transcript._simplepath), file=ofh_read_tracking)
                for readname in readnames:
                    print("read:\t{}\n{}".format(readname,
                                                 self._read_name_to_multipath[readname].get_simple_path()),
                          file=ofh_read_tracking)
                print("\n", file=ofh_read_tracking)
            else:
                print("\t".join([gene_id, transcript_id, ",".join(readnames)]), file=ofh_read_tracking)
            """

        return

    @staticmethod
    def get_gene_read_counts(frac_read_assignments, transcript_id_to_transcript_obj):
        gene_id_to_read_count = defaultdict(int)
        for (
            transcript_id,
            transcript_read_frac_assignments,
        ) in frac_read_assignments.items():
            gene_id = transcript_id_to_transcript_obj[transcript_id].get_gene_id()
            for mp, frac_assigned in transcript_read_frac_assignments.items():
                gene_id_to_read_count[gene_id] += frac_assigned * mp.get_read_weight()

        return gene_id_to_read_count

    def get_mp_read_count(self, mp):
        return mp.get_read_count()
