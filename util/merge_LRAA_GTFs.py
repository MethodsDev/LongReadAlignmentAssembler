#!/usr/bin/env python3

"""
merge_LRAA_GTFs.py - Merge multiple LRAA GTF outputs into a unified annotation

This script merges LRAA GTF files by:
1. Reading input transcripts from multiple GTF files
2. Building a splice graph for each contig/strand
3. Reconstructing a merged set of isoforms
4. Optionally applying Leiden community clustering for gene assignment

Important modes:
  TSS/PolyA boundary annotations on the input GTFs are respected by DEFAULT (LRAA
  models TSS/PolyA in both HiFi and non-HiFi modes, so this is no longer gated on a
  --HiFi flag).
  --ignore_TSS_POLYA: ignore those annotations when merging (the former non-HiFi /
          LowFi merge behavior).
  --CPU: each contig/strand is merged independently, so units run in parallel
          forked workers (default 'auto': the cores granted, capped by the memory
          granted); output is identical to --CPU 1.

The output includes:
  - <output>.gtf: Merged transcript annotations
  - <output>.gtf.tracking.tsv: Provenance tracking linking merged transcripts
    back to their source GTF files and original transcript IDs
"""

import sys, os, re

sys.path.insert(
    0, os.path.sep.join([os.path.dirname(os.path.realpath(__file__)), "../pylib"])
)

from Splice_graph import Splice_graph  # type: ignore
from Transcript import Transcript, GTF_contig_to_transcripts  # type: ignore
from GenomeFeature import Exon, Intron, TSS, PolyAsite  # type: ignore
from MultiPath import MultiPath  # type: ignore
from MultiPathGraphNode import MultiPathGraphNode  # type: ignore
from LRAA import LRAA  # type: ignore
import LRAA_Globals  # type: ignore
import gc
import logging
import multiprocessing
import traceback
import argparse
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
import Util_funcs  # type: ignore
import TranscriptFiltering  # type: ignore
import CountedGenes  # type: ignore
import ReferenceSupport  # type: ignore

FORMAT = (
    "%(asctime)-15s %(levelname)s %(module)s.%(name)s.%(funcName)s:\n\t%(message)s\n"
)

logger = logging.getLogger()

# Reconfigure logging to ensure visible output on terminal even if other modules already set handlers.
def _configure_logging(debug=False):
    # Remove any pre-existing handlers to avoid duplicate or suppressed output
    try:
        for h in list(logger.handlers):
            logger.removeHandler(h)
    except Exception:
        pass

    logger.setLevel(logging.DEBUG if debug else logging.INFO)

    # Stream handler for stdout (INFO and below)
    class StdoutFilter(logging.Filter):
        def filter(self, record):
            return record.levelno <= logging.INFO

    sh_out = logging.StreamHandler(stream=sys.stdout)
    sh_out.setLevel(logging.DEBUG)
    sh_out.addFilter(StdoutFilter())
    sh_out.setFormatter(logging.Formatter(FORMAT))
    logger.addHandler(sh_out)

    # Stream handler for stderr (WARNING and above)
    sh_err = logging.StreamHandler(stream=sys.stderr)
    sh_err.setLevel(logging.WARNING)
    sh_err.setFormatter(logging.Formatter(FORMAT))
    logger.addHandler(sh_err)

    # Basic exception hook to ensure uncaught exceptions print traceback to stderr
    def _excepthook(exc_type, exc, tb):
        try:
            logger.error("Uncaught exception: %s", exc)
            traceback.print_exception(exc_type, exc, tb, file=sys.stderr)
        except Exception:
            pass
    sys.excepthook = _excepthook


_configure_logging(debug=False)


# Boundary-support thresholds that Splice_graph applies to TSS/PolyA nodes once they exist:
# _eliminate_low_support_TSS purges a site below min_TSS_iso_fraction of its component's total
# boundary support and then walks neighbours purging any alt site at or below
# max_frac_alt_TSS_from_degradation of a dominant one; _eliminate_low_support_PolyA applies
# min_PolyA_iso_fraction the same way.
#
# Those tests are written for read pileups, where a minority 5' end really is likely to be a
# degradation product. Merge inputs are annotations: a site's "support" is just how many input
# models assert that coordinate, so a model rebuilt in a minority of clusters carries a minority
# boundary and gets its node purged -- after which its path is indistinguishable from an
# unannotated contained path and _validate_pairwise_incompatibilities absorbs it into any longer
# model that spans it. That deletes exactly the cell-type-restricted models a merge exists to
# preserve, so the thresholds are off here unless asked for.
#
# Not touched: min_alignments_define_TSS_site / min_alignments_define_polyA_site, which govern
# whether a site is called at all rather than pruning one already called.
BOUNDARY_SUPPORT_FILTERS = (
    "min_TSS_iso_fraction",
    "min_PolyA_iso_fraction",
    "max_frac_alt_TSS_from_degradation",
)


def configure_boundary_support_filters(apply_filters):
    """Zero the boundary-support thresholds unless the caller asked to keep them."""

    if apply_filters:
        logger.info(
            "Boundary-support filters left at their defaults: %s",
            ", ".join(
                f"{key}={LRAA_Globals.config[key]}" for key in BOUNDARY_SUPPORT_FILTERS
            ),
        )
        return

    for key in BOUNDARY_SUPPORT_FILTERS:
        LRAA_Globals.config[key] = 0.0

    logger.info(
        "Boundary-support filters disabled for the merge (%s = 0); "
        "an annotated TSS/PolyA is kept however few inputs assert it. "
        "Use --apply_boundary_support_filters to restore them.",
        ", ".join(BOUNDARY_SUPPORT_FILTERS),
    )


def resolve_num_workers(cpu_arg):
    # Same semantics as the SQANTI-like util's --CPU: 'auto' takes the cores actually
    # granted (affinity and cgroup quota, Util_funcs.granted_cpus); an explicit count
    # is honored as given. 1 is the serial path.
    if cpu_arg != "auto":
        try:
            num_workers = int(cpu_arg)
        except ValueError:
            exit(
                "Error, --CPU must be a whole number or 'auto', not {}".format(cpu_arg)
            )
        if num_workers < 1:
            exit("Error, --CPU must be at least 1")
        return num_workers

    num_workers = Util_funcs.granted_cpus()
    logger.info("--CPU auto: {} core(s) granted".format(num_workers))
    return num_workers


def cap_workers_by_memory(num_workers, worker_mem_GB, is_auto):
    """Fit the worker count to the memory this process is granted.

    Called after parsing, when the parent's own footprint is known: the parsed
    inputs (~4.9 GB for 14 whole-genome PBMC cluster gtfs) are shared with forked
    workers, and each worker adds its unit's splice graph and contig sequence on
    top (~5 GB for chr1/chr2-size units; worker_mem_GB budgets for it). 'auto'
    is capped to what fits in 90% of the granted memory (cgroup limit, else the
    host's MemTotal); an explicit --CPU is kept, with a warning if it looks too big.
    """
    granted = Util_funcs.granted_memory()
    parent = Util_funcs.current_rss() or 0
    if granted is None or num_workers <= 1:
        return num_workers

    per_worker = worker_mem_GB * 2**30
    fits = max(1, int((0.9 * granted - parent) // per_worker))
    GiB = 2**30
    if is_auto:
        if fits < num_workers:
            logger.info(
                "--CPU auto: {} worker(s), not {}: {:.1f} GiB granted, {:.1f} GiB "
                "held by the parsed inputs, ~{:.1f} GiB per worker "
                "(--worker_mem_GB)".format(
                    fits, num_workers, granted / GiB, parent / GiB, worker_mem_GB
                )
            )
        return min(num_workers, fits)

    if fits < num_workers:
        logger.warning(
            "--CPU {}: estimated to need ~{:.1f} GiB ({:.1f} GiB parsed inputs + "
            "{} x {:.1f} GiB) of {:.1f} GiB granted; --CPU auto would use {}".format(
                num_workers,
                (parent + num_workers * per_worker) / GiB,
                parent / GiB,
                num_workers,
                worker_mem_GB,
                granted / GiB,
                fits,
            )
        )
    return num_workers


# Units are merged in forked workers, never spawned: a worker relies on the module
# state main() set up (LRAA_Globals.config, LRAA_MODE, DEBUG, the parsed input
# transcripts below), which a fork inherits and a spawn or forkserver child would
# re-import as defaults. Requested explicitly because forkserver becomes the Linux
# default in Python 3.14. Without fork the merge runs serially.
MERGE_FORK_CONTEXT = (
    multiprocessing.get_context("fork") if sys.platform.startswith("linux") else None
)

# Set by main() before any unit is merged, read by the per-unit code in this process
# and in forked workers: the parsed inputs keyed by contig^strand (so a worker is
# handed only the key, not its transcripts pickled), and the Transcript id counter as
# parsing left it.
_UNIT_INPUTS = None
_POST_PARSE_TRANSCRIPT_COUNTER = 0

# Class-level id counters that tick across every unit a process merges.
_ID_COUNTER_CLASSES = (
    (Exon, "exon_id_counter"),
    (Intron, "intron_id_counter"),
    (TSS, "TSS_id_counter"),
    (PolyAsite, "polyA_counter"),
    (MultiPath, "MP_id_counter"),
    (MultiPathGraphNode, "mp_id_counter"),
)


def reset_unit_state():
    """Put the per-process state a unit can see back where parsing left it.

    Each unit (one contig and strand) is merged from its own splice graph, but the
    objects built for it take ids from class-level counters (E:n, I:n, TSS:n,
    POLYA:n, MPn, mpnx) and read ids from the process's read-name store, and both
    keep counting across units. Those values can reach the output: multipath-graph
    nodes are sorted with their id as a last tie-break, compared as STRINGS
    ("mp99x" > "mp100x"), so where a counter starts changes order. (Transcript.
    structural_sort_key, which numbers isoforms, now ranks exon coordinates ahead of
    the node-id path, so the ids no longer decide isoform numbers.) A unit would
    otherwise depend on which units its process merged before it, which differs
    between the serial run and every worker. Resetting here, at the top of every
    unit on both paths, makes a unit's output a function of its own inputs only.

    The Transcript counter goes back to its post-parse value, not 0, so transcripts
    built here never share an internal id with a parsed input transcript.

    SAFE ONLY BECAUSE UNITS NEVER SHARE A PROCESS AT THE SAME TIME. The counters
    are class attributes, one copy per process. Workers are separate processes
    (ProcessPoolExecutor, fork), each with its own copy, and each runs its units one
    after another, so this reset only ever lands between two units of the same
    process. Under threads it would restart numbering underneath a unit still in
    progress in another thread, handing out ids that unit already uses. Do not move
    this merge onto threads without first moving these counters off the classes.
    """

    for cls, attr in _ID_COUNTER_CLASSES:
        setattr(cls, attr, 0)
    Transcript.trans_id_counter = _POST_PARSE_TRANSCRIPT_COUNTER

    # LRAA.build_multipath_graph opens a fresh pair when these are None.
    for store_attr in ("READ_NAME_STORE", "MP_READ_ID_STORE"):
        store = getattr(LRAA_Globals, store_attr, None)
        if store is not None:
            try:
                store.close()
            except Exception:
                pass
        setattr(LRAA_Globals, store_attr, None)
    LRAA_Globals.SYNTHETIC_READ_IDS.clear()


def merge_stranded_contig(stranded_contig, transcript_list, genome_fasta_file):
    """Merge one contig^strand unit; the serial loop and the workers both call this.

    Returns (gtf_text, tracking_records): the unit's GTF records as one string, and
    its tracking rows in output order.
    """

    reset_unit_state()

    contig_acc, contig_strand = stranded_contig.split("^")

    contig_seq_str = Util_funcs.retrieve_contig_seq_from_fasta_file(
        contig_acc, genome_fasta_file
    )

    ## Build Splice Graph
    logger.info(f"\n// -building splice graph for {contig_acc}")
    sg = Splice_graph()
    sg.build_splice_graph_for_contig(
        contig_acc,
        contig_strand,
        contig_seq_str,
        alignments_bam_file=None,
        region_lend=None,
        region_rend=None,
        input_transcripts=transcript_list,
        quant_mode=False,
    )

    lraa_obj = LRAA(sg)

    # The inputs as given: the merged models' reference identity is read from all of
    # them, including any the path mapping below drops.
    input_transcripts = list(transcript_list)

    # Assign paths and filter out transcripts that couldn't be mapped
    transcript_list = lraa_obj.assign_transcripts_paths_in_graph(transcript_list)

    lraa_obj.build_multipath_graph(
        contig_acc,
        contig_strand,
        contig_seq_str,
        bam_file=None,
        input_transcripts=transcript_list,
    )

    # Define merged isoforms
    logger.info(f"\n// -begin merge of isoforms for {contig_acc}")
    transcripts = lraa_obj.reconstruct_isoforms()

    # Optional final reclustering/refinement + reporting
    # This will also trigger neighbor-Jaccard pair reporting if configured
    try:
        transcripts = Transcript.recluster_transcripts_to_genes(
            transcripts, contig_acc, contig_strand
        )
    except Exception as e:
        # fallback to original transcripts if reclustering fails for any reason
        logger.warning(
            f"Reclustering/refinement skipped due to error: {e}. Proceeding with original transcripts."
        )

    # Containment prune across clusters. Each per-cluster run absorbs a model with no
    # terminal feature of its own (no TSS; PolyA shared with, or absent from, a model
    # that contains it) into its container (prune_likely_degradation_products). A
    # cluster where the container is weak or absent keeps the truncation, and without
    # this step the merge carries it next to the container rebuilt elsewhere. Only the
    # structural 5' truncation cases apply: a merge has no reads to weigh.
    if LRAA_Globals.config.get("merge_prune_degradation_products", False):
        num_before = len(transcripts)
        transcripts, pruned_pairs = (
            TranscriptFiltering.prune_contained_truncations_structural(
                transcripts,
                contig_strand,
                LRAA_Globals.config["max_dist_between_alt_polyA_sites"],
            )
        )
        logger.info(
            "[%s%s] -merge degradation prune: %d of %d models absorbed into a container",
            contig_acc,
            contig_strand,
            num_before - len(transcripts),
            num_before,
        )
        for pruned_id, container_id in pruned_pairs:
            logger.debug("merge prune: %s absorbed into %s", pruned_id, container_id)

    transfer_reference_identity(transcripts, input_transcripts)

    # 3'-end annotation, RECOMPUTED rather than carried over from the inputs.
    # reconstruct_isoforms builds new Transcript objects out of multipaths, so an
    # input's PAS/InternalPriming metadata is gone by here -- every merged model
    # was emitted without them, and a single-cell catalog is produced by this
    # script, so its consumers had no polyadenylation-signal or internal-priming
    # annotation at all.
    #
    # Recomputing is not merely the easier repair, it is the correct one: these
    # describe the genome around a model's OWN 3' terminus, and a merged model's
    # terminus need not coincide with any single input's. Copying by coordinate
    # would leave models whose end moved during the merge either unannotated or,
    # worse, labelled with a neighbour's motif.
    #
    # Annotation only. delete=False, and no reference is supplied for the
    # known-3'-end reprieve, because a merge reconciles catalogs and is not where
    # models are filtered; the sources already applied their own policy. (The one
    # exception is the containment prune above, which re-applies a per-source rule
    # that a source lacking the container could not apply.)
    transcripts = TranscriptFiltering.annotate_polyA_signal(
        transcripts, contig_seq_str, contig_strand
    )
    transcripts = TranscriptFiltering.filter_internally_primed_transcripts(
        transcripts,
        contig_seq_str,
        contig_strand,
        known_transcripts=None,
        restrict_filter_to_monoexonic=False,
        delete=False,
    )

    ## report transcripts in GTF format
    logger.info(
        "writing gtf output for {} [{}] containing {} transcripts".format(
            contig_acc, contig_strand, len(transcripts)
        )
    )

    gtf_chunks = []
    tracking_records = []

    for transcript in transcripts:
        gtf_chunks.append(transcript.to_GTF_format(include_TPM=False) + "\n")

        # Build tracking provenance rows from synthetic read names supporting this transcript
        try:
            # gather all names across assigned multipath evidences (usually one)
            name_to_weight = dict()  # key: (src, tid) -> { 'TSS':bool, 'PolyA':bool, 'n':int }
            for mp in transcript.get_multipaths_evidence_assigned():
                for rn in mp.get_read_names():
                    if not isinstance(rn, str):
                        continue
                    if not rn.startswith("fake_for_merge|"):
                        continue
                    # parse tokens like key=value separated by |
                    try:
                        parts = rn.split("|")
                        kv = {}
                        for p in parts[1:]:  # skip prefix
                            if "=" in p:
                                k, v = p.split("=", 1)
                                kv[k] = v
                        src = kv.get("src", "unknown")
                        tid = kv.get("tid", "unknown")
                        flags_str = kv.get("flags", "-")
                        n_str = kv.get("n", "1")
                        has_TSS = 1 if ("TSS" in flags_str.split(",")) else 0
                        has_PolyA = 1 if ("PolyA" in flags_str.split(",")) else 0
                        n = int(n_str) if n_str.isdigit() else 1
                        key = (src, tid)
                        prev = name_to_weight.get(key)
                        if prev is None:
                            name_to_weight[key] = {
                                "TSS": has_TSS,
                                "PolyA": has_PolyA,
                                "n": n,
                            }
                        else:
                            # ensure flags reflect any True seen; keep n as the maximum encountered
                            prev["TSS"] = 1 if (prev["TSS"] or has_TSS) else 0
                            prev["PolyA"] = 1 if (prev["PolyA"] or has_PolyA) else 0
                            prev["n"] = max(prev["n"], n)
                    except Exception:
                        continue

            # Sorted: the names arrive by iterating sets of strings, whose order
            # follows the per-process hash seed, so unsorted rows came out in a
            # different order on every run, serial or not.
            for (src, tid), info in sorted(name_to_weight.items()):
                tracking_records.append(
                    {
                        "merged_transcript_id": transcript.get_transcript_id(),
                        "merged_gene_id": transcript.get_gene_id(),
                        "contig": contig_acc,
                        "strand": contig_strand,
                        "source_gtf": src,
                        "source_transcript_id": tid,
                        "source_has_TSS": info["TSS"],
                        "source_has_PolyA": info["PolyA"],
                        # contribution_count intentionally omitted from output (was info["n"]) as it's configuration-dependent
                    }
                )
        except Exception:
            pass

    return "".join(gtf_chunks), tracking_records


def transfer_reference_identity(merged_transcripts, input_transcripts):
    """Set the merged models' reference identity from the inputs'.

    reconstruct_isoforms builds new models, so what the inputs recorded is carried by
    intron chain: a merged chain is a reference chain when any input carrying it says so
    (is_reference_splice_pattern_source: a cluster GTF's or the pooled GTF's
    ref_splice_pattern "True", or any reference annotation row), and its ref_FSM_reads
    is the largest count an input carries for it -- the pooled GTF's count, which each
    cluster run inherited, unless a cluster scanned its own bam. Single-exon models are
    re-judged against the inputs' reference single-exon transcripts. A merge
    reconciles catalogs and filters nothing here (merge_prune_degradation_products runs
    before this), so nothing here is used for a decision; it
    is written so the merged GTF can guide or be merged again.
    """
    if LRAA_Globals.config["ref_splice_pattern_reprieve"]:
        ref_splice_hashes = set()
        hash_to_ref_FSM_reads = dict()
        for transcript in input_transcripts:
            if not transcript.is_reference_splice_pattern_source():
                continue
            splice_hash = transcript.get_splice_hash()
            ref_splice_hashes.add(splice_hash)
            num_reads = transcript.get_ref_FSM_reads()
            if num_reads is not None:
                hash_to_ref_FSM_reads[splice_hash] = max(
                    hash_to_ref_FSM_reads.get(splice_hash, 0), num_reads
                )

        for transcript in merged_transcripts:
            if not transcript.has_introns():
                continue
            splice_hash = transcript.get_splice_hash()
            is_reference_chain = splice_hash in ref_splice_hashes
            transcript.set_has_novel_splice_pattern(not is_reference_chain)
            transcript.set_ref_splice_pattern(is_reference_chain)
            if is_reference_chain:
                transcript.set_ref_FSM_reads(hash_to_ref_FSM_reads.get(splice_hash))

    if LRAA_Globals.config["ref_supported_monoexonic"]:
        ReferenceSupport.assign_ref_supported_monoexonic(
            merged_transcripts, input_transcripts
        )


def _merge_unit_worker(stranded_contig, genome_fasta_file):
    # Worker: gets only the unit key; its transcripts come from the forked _UNIT_INPUTS.
    return merge_stranded_contig(
        stranded_contig, _UNIT_INPUTS[stranded_contig], genome_fasta_file
    )


def iter_merged_units(unit_inputs, genome_fasta_file, num_workers):
    """Yield (stranded_contig, gtf_text, tracking_records) in unit_inputs order.

    Serial when num_workers is 1 (or fork is unavailable): each unit is merged and
    yielded in turn. Otherwise units are merged in forked workers, largest first so
    the big contigs are not left to the end, and yielded in the serial order once all
    are done.
    """

    global _UNIT_INPUTS
    _UNIT_INPUTS = unit_inputs

    unit_keys = list(unit_inputs.keys())
    num_workers = min(num_workers, len(unit_keys))

    if num_workers > 1 and MERGE_FORK_CONTEXT is None:
        logger.warning(
            "--CPU {}: forked workers are unavailable on {}; merging serially".format(
                num_workers, sys.platform
            )
        )
        num_workers = 1

    if num_workers <= 1:
        for stranded_contig in unit_keys:
            gtf_text, tracking_records = merge_stranded_contig(
                stranded_contig, unit_inputs[stranded_contig], genome_fasta_file
            )
            yield stranded_contig, gtf_text, tracking_records
        return

    logger.info(
        "Merging {} contig/strand units with {} workers".format(
            len(unit_keys), num_workers
        )
    )

    submit_order = sorted(unit_keys, key=lambda k: -len(unit_inputs[k]))

    # The parsed inputs are shared with the workers copy-on-write. Freezing them out
    # of the collector stops a worker's gc passes from writing to (and so copying)
    # every page of the parent's heap.
    gc.collect()
    gc.freeze()

    results = dict()
    try:
        with ProcessPoolExecutor(
            max_workers=num_workers, mp_context=MERGE_FORK_CONTEXT
        ) as executor:
            futures = {
                executor.submit(_merge_unit_worker, k, genome_fasta_file): k
                for k in submit_order
            }
            for num_done, future in enumerate(as_completed(futures), start=1):
                k = futures[future]
                try:
                    results[k] = future.result()
                except BaseException:
                    # don't sit through the queued units before reporting the failure
                    executor.shutdown(wait=False, cancel_futures=True)
                    raise
                logger.info("[{}/{}] merged: {}".format(num_done, len(unit_keys), k))
    finally:
        gc.unfreeze()

    for stranded_contig in unit_keys:
        gtf_text, tracking_records = results.pop(stranded_contig)
        yield stranded_contig, gtf_text, tracking_records


def _carry_forward_counted_genes(
    gtf_files, chr_restrict, strand_restrict, skip_contigs, ofh, tracking_records
):
    """Write the union of the inputs' count-only gene models, each from the first input
    that has it, and one provenance row per input that does. Returns how many models.

    An input reports only the models its own reads reached, so the sets differ; a given
    model is the same annotation transcript everywhere.
    """
    tag = re.compile(r'(?:^|[;\s]){} "'.format(CountedGenes.TAG))
    written = {}
    for gtf_file in gtf_files:
        ids_here = set()
        with open(gtf_file, "rt") as fh:
            for line in fh:
                cols = line.rstrip("\n").split("\t")
                if line.startswith("#") or len(cols) < 9 or cols[0] in skip_contigs:
                    continue
                if chr_restrict is not None and cols[0] != chr_restrict:
                    continue
                if strand_restrict is not None and cols[6] != strand_restrict:
                    continue
                tid_m = re.search(r'transcript_id "([^"]*)"', cols[8])
                if tid_m is None:
                    continue
                key = (tid_m.group(1), cols[0], cols[6])
                if cols[2] == "transcript" and tag.search(cols[8]):
                    ids_here.add(key)
                    written.setdefault(key, gtf_file)
                    gid_m = re.search(r'gene_id "([^"]*)"', cols[8])
                    tracking_records.append(
                        {
                            "merged_transcript_id": key[0],
                            "merged_gene_id": gid_m.group(1) if gid_m else "",
                            "contig": cols[0],
                            "strand": cols[6],
                            "source_gtf": os.path.basename(gtf_file),
                            "source_transcript_id": key[0],
                            "source_has_TSS": 0,
                            "source_has_PolyA": 0,
                        }
                    )
                # transcript rows precede their exons in every GTF LRAA writes
                if key in ids_here and written[key] == gtf_file:
                    ofh.write(line if line.endswith("\n") else line + "\n")
    return len(written)


def main():

    parser = argparse.ArgumentParser(
        description="Merge LRAA gtfs",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )

    parser.add_argument(
        "--gtf",
        type=str,
        required=True,
        nargs="+",
        help="LRAA gtfs to merge",
    )

    # The pooled (all-cells) run of a cluster-guided pipeline. Its models enter the
    # merge like any input's, so structures that needed the pooled depth are kept even
    # where the per-cluster runs, each at a fraction of it, lost them. Its TSS/PolyA
    # read counts are NOT summed with the clusters' -- largely the same reads -- but
    # added only where they exceed the cluster support around a site
    # (Splice_graph._fold_in_pooled_site_support).
    parser.add_argument(
        "--config_update",
        default=None,
        help="json file of LRAA_Globals.config overrides, applied before the merge",
    )

    parser.add_argument(
        "--pooled_gtf",
        type=str,
        default=None,
        help="LRAA gtf from the pooled (all-cells) run: merged in as a structure "
        "source, with its TSS/PolyA support counted only beyond the per-cluster support",
    )

    parser.add_argument("--genome", type=str, required=True, help="target genome file")

    parser.add_argument(
        "--output_gtf",
        type=str,
        default="LRAA.merged.gtf",
        help="prefix for output filenames",
    )

    parser.add_argument(
        "--exclude_SE_transcripts",
        action="store_true",
        default=False,
        help="exclude single-exon isoforms from the merge",
    )

    # An oversimplified contig is not a merge target. Its models were never
    # assembled -- LRAA collapsed the contig deliberately, into one aggregate gene
    # spanning the whole contig on each strand so the two strands count separately,
    # or into the reference models as-is when an annotation was supplied -- so there
    # is nothing across the inputs to reconcile. Running the merge over them anyway
    # round-trips each model through splice-graph construction and
    # reconstruct_isoforms(), which re-derives it: MEASURED on a chrM whose input
    # models span 1-16569, the output spans 1-16570 -- one base past the contig end,
    # an invalid GTF coordinate -- and the OVSIMP identity is replaced by
    # comp-N:iso-N. Both are consequences of reconstructing what only needed copying.
    #
    # No separate source file is needed: every input to this merge already carries
    # the contig's records, and for an oversimplified contig they are identical
    # across inputs. So one input supplies them and the rest are a free consistency
    # check on that assumption.
    parser.add_argument(
        "--oversimplify",
        type=str,
        default=None,
        help="contigs whose annotations are carried forward VERBATIM from the "
        "inputs instead of being merged, named as the genome fasta spells them, "
        "comma- or whitespace-separated (e.g. 'chrM,M')",
    )

    parser.add_argument(
        "--debug",
        "-d",
        action="store_true",
        default=False,
        help="debug mode, more verbose",
    )

    # Community clustering controls (mirrors main LRAA CLI)
    parser.add_argument(
        "--no_use_community_clustering",
        action="store_true",
        default=False,
        help=(
            "Disable Leiden community clustering for transcript→gene assignment (enabled by default)."
        ),
    )

    parser.add_argument(
        "--community_resolution",
        type=float,
        default=LRAA_Globals.config["community_resolution"],
        help=(
            "Leiden resolution parameter (higher → more communities)."
        ),
    )

    parser.add_argument(
        "--community_random_seed",
        type=int,
        default=LRAA_Globals.config["community_random_seed"],
        help=(
            "Random seed for Leiden community clustering."
        ),
    )

    parser.add_argument(
        "--store_backend",
        default=LRAA_Globals.config.get("store_backend", "memory"),
        choices=["auto", "lmdb", "sqlite", "memory"],
        help=(
            "Storage backend for read tracking stores (ReadNameStore/MpReadIdStore). "
            "Choices: auto (prefer lmdb, fallback sqlite), lmdb, sqlite, memory."
        ),
    )

    parser.add_argument(
        "--ignore_TSS_POLYA",
        action="store_true",
        default=False,
        help=(
            "Ignore the TSS/PolyA annotations on the input GTFs when merging (the former "
            "non-HiFi / LowFi merge behavior). By DEFAULT the merge now RESPECTS TSS/PolyA "
            "boundaries from the inputs -- LRAA models TSS/PolyA in both HiFi and non-HiFi "
            "modes, so there is no longer a reason to gate it on a --HiFi flag."
        ),
    )

    parser.add_argument(
        "--apply_boundary_support_filters",
        action="store_true",
        default=False,
        help=(
            "Keep the TSS/PolyA support thresholds at their defaults during the merge "
            "(min_TSS_iso_fraction, min_PolyA_iso_fraction, "
            "max_frac_alt_TSS_from_degradation). They are zeroed by default here because "
            "merge support counts input models, not reads, so a boundary asserted by a "
            "minority of inputs is purged and its model is then absorbed into any longer "
            "model containing it."
        ),
    )

    parser.add_argument(
        "--contig",
        type=str,
        default=None,
        help=(
            "Restrict merge to specific contig. Can be chromosome name (e.g., 'chr2') "
            "or chromosome with strand (e.g., 'chr2+' or 'chr2-'). Reduces memory usage."
        ),
    )

    parser.add_argument(
        "--CPU",
        type=str,
        default="auto",
        help=(
            "worker processes merging contig/strand units in parallel: a number, or "
            "'auto' for the cores this process is granted (affinity and cgroup quota). "
            "1 merges serially. Output is identical either way. Each worker holds one "
            "unit's splice graph and contig sequence, several GB for the largest human "
            "chromosomes, on top of the parsed inputs it shares with the parent, so "
            "'auto' is also capped by the memory granted (see --worker_mem_GB)."
        ),
    )

    parser.add_argument(
        "--worker_mem_GB",
        type=float,
        default=6.0,
        help=(
            "memory budgeted per worker when --CPU auto sizes the pool against the "
            "memory granted. MEASURED ~5 GB per worker on chr1/chr2-size units of 14 "
            "whole-genome PBMC cluster gtfs."
        ),
    )

    args = parser.parse_args()

    num_workers = resolve_num_workers(args.CPU)
    cpu_is_auto = args.CPU == "auto"

    if args.debug:
        LRAA_Globals.DEBUG = True
        _configure_logging(debug=True)
        logger.debug("Debug logging enabled for merge script.")

    # No --HiFi here, deliberately. LRAA's --HiFi preset (pylib/HiFiPreset.py) changes
    # thresholds that cannot act in a merge: the alternative-splice and isoform minimum
    # fractions and adjacent splice-boundary aggregation prune only NON-reference
    # introns, and every intron here comes from an input model, so all of them count as
    # reference; exon spurs overlapping an input exon are always kept; the identity
    # floor and rescue indel limit act on read alignments, which a merge does not have.
    # Measured on the v0.51.0 PBMC chr22 merge (14 cluster GTFs + pooled): byte-identical
    # with and without the HiFi values, and the genome-wide PBMC and FTD merges keep
    # every input intron. Revisit only if the merge ever prunes its own input models.
    #
    # Merge collapses isoforms via simple-path equivalence; fracturing the splice
    # graph at every input transcript boundary breaks that equivalence and prevents
    # collapsing of transcripts whose starts/ends differ within the alt-TSS/PolyA
    # window. Disable it for the merge tool regardless of mode.
    LRAA_Globals.config["fracture_splice_graph_at_input_transcript_bounds"] = False
    if args.config_update:
        import json

        with open(args.config_update, "rt") as fh:
            for key, value in json.load(fh).items():
                if key not in LRAA_Globals.config:
                    exit("Error, unknown config key in --config_update: {}".format(key))
                LRAA_Globals.config[key] = value

    # TSS/PolyA boundaries from the input GTFs are respected by DEFAULT now: LRAA models
    # them in both HiFi and non-HiFi modes, so the merge no longer gates this on --HiFi.
    # --ignore_TSS_POLYA restores the former non-HiFi behavior of ignoring them.
    if args.ignore_TSS_POLYA:
        LRAA_Globals.config["infer_TSS"] = False
        LRAA_Globals.config["infer_PolyA"] = False
        logger.info("--ignore_TSS_POLYA: TSS/PolyA annotations from input GTFs will be IGNORED during merge.")
    else:
        LRAA_Globals.config["infer_TSS"] = True
        LRAA_Globals.config["infer_PolyA"] = True
        logger.info("TSS/PolyA annotations from input GTFs will be respected during merge (default).")

    configure_boundary_support_filters(args.apply_boundary_support_filters)

    LRAA_Globals.LRAA_MODE = "MERGE"

    # Set store backend behavior and propagate to env so helpers honor it
    resolved_backend = (args.store_backend or "memory").lower()
    LRAA_Globals.config["store_backend"] = resolved_backend
    try:
        if resolved_backend == "memory":
            os.environ["LRAA_READSTORE_BACKEND"] = "memory"
        elif resolved_backend == "sqlite":
            os.environ["LRAA_READSTORE_BACKEND"] = "sqlite"
        elif resolved_backend == "lmdb":
            os.environ["LRAA_READSTORE_BACKEND"] = "lmdb"
            try:
                import lmdb  # type: ignore  # noqa: F401
            except Exception:
                sys.exit("Error: --store_backend lmdb requested but python-lmdb is not installed.")
        else:  # auto
            os.environ.pop("LRAA_READSTORE_BACKEND", None)
    except Exception:
        pass

    logger.info("merge store backend: %s", resolved_backend)

    # These --community_* defaults are seeded from LRAA_Globals.config above, so an
    # absent flag writes the config's own value back and changes nothing; only an
    # explicit flag moves a setting. The negated flag is conditional because absent
    # means False, which would otherwise force clustering on over a config saying off.
    if args.no_use_community_clustering:
        LRAA_Globals.config["use_community_clustering"] = False
    LRAA_Globals.config["community_resolution"] = args.community_resolution
    LRAA_Globals.config["community_random_seed"] = args.community_random_seed

    logger.info(
        "Community clustering settings (merge): use=%s, resolution=%.3f, seed=%d",
        LRAA_Globals.config["use_community_clustering"],
        LRAA_Globals.config["community_resolution"],
        LRAA_Globals.config["community_random_seed"],
    )

    gtf_list = args.gtf
    genome_fasta_file = args.genome
    output_gtf = args.output_gtf
    exclude_SE = args.exclude_SE_transcripts

    # Same tokenization as LRAA's own --oversimplify (LRAA:1892-1894), so a value
    # that names a contig there names it here.
    oversimplify_contigs = set()
    if args.oversimplify:
        oversimplify_contigs = {
            t for t in re.split(r"[\s,]+", args.oversimplify.strip()) if t
        }

    if oversimplify_contigs:
        logger.info(
            "-oversimplify contig(s) {}: records carried forward VERBATIM from the "
            "inputs, not merged".format(",".join(sorted(oversimplify_contigs)))
        )

    pooled_gtf = args.pooled_gtf
    if pooled_gtf is not None:
        if os.path.abspath(pooled_gtf) in {os.path.abspath(f) for f in gtf_list}:
            exit("Error, --pooled_gtf {} is also listed under --gtf".format(pooled_gtf))
        if os.path.basename(pooled_gtf) in {os.path.basename(f) for f in gtf_list}:
            # provenance and per-source support are keyed on the basename
            exit("Error, --pooled_gtf shares its file name with a --gtf input")

    if len(gtf_list) + (pooled_gtf is not None) < 2 and not LRAA_Globals.DEBUG:
        exit("Error, need at least two gtf files to merge")

    # Parse --contig parameter to determine chromosome and strand restrictions
    chr_restrict = None
    strand_restrict = None
    if args.contig:
        if args.contig.endswith(('+', '-')):
            # Chromosome with strand: e.g., 'chr2+' or 'chr2-'
            chr_restrict = args.contig[:-1]
            strand_restrict = args.contig[-1]
            logger.info(f"Restricting merge to contig={chr_restrict}, strand={strand_restrict}")
        else:
            # Chromosome only: e.g., 'chr2' (both strands)
            chr_restrict = args.contig
            strand_restrict = None
            logger.info(f"Restricting merge to contig={chr_restrict} (both strands)")

    ofh = open(output_gtf, "wt")
    tracking_records = []  # accumulate provenance rows across contigs/strands

    contig_strand_to_input_transcripts = defaultdict(list)
    counted_gene_inputs = []

    for gtf_file in gtf_list + ([pooled_gtf] if pooled_gtf is not None else []):
        is_pooled = gtf_file is pooled_gtf
        logger.info(
            f"-capturing input transcripts from {'pooled ' if is_pooled else ''}gtf {gtf_file}"
        )
        contig_to_input_transcripts = (
            GTF_contig_to_transcripts.parse_GTF_to_Transcripts(
                gtf_file,
                chr_restrict=chr_restrict,
                strand_restrict=strand_restrict
            )
        )
        # Inputs must say which of their models stand for reference transcripts. Rows
        # this merge does not merge are exempt: oversimplified contigs (copied below)
        # and, with --exclude_SE_transcripts, single-exon rows.
        ReferenceSupport.validate_guide_transcripts(
            [
                transcript
                for contig, transcript_obj_list in contig_to_input_transcripts.items()
                if contig not in oversimplify_contigs
                for transcript in transcript_obj_list
                if transcript.has_introns() or not exclude_SE
            ],
            gtf_file,
        )
        for contig, transcript_obj_list in contig_to_input_transcripts.items():
            # Dropped BEFORE the merge sees them rather than filtered out of its
            # output: these are the per-input namespaced duplicates, and the
            # authoritative records are copied from --carry_forward_gtf below.
            if contig in oversimplify_contigs:
                continue
            for transcript in transcript_obj_list:
                if CountedGenes.TAG in transcript.get_meta():
                    # reference models that were only counted, never reconstructed:
                    # nothing to merge, carried below
                    if gtf_file not in counted_gene_inputs:
                        counted_gene_inputs.append(gtf_file)
                    continue
                if exclude_SE and not transcript.has_introns():
                    logger.debug("-excluding SE isoform: {}".format(transcript))
                    continue

                # annotate source GTF basename for later provenance encoding
                try:
                    src_basename = os.path.basename(gtf_file)
                    transcript.add_meta("source_gtf", src_basename)
                    if is_pooled:
                        transcript.add_meta("merge_input_role", "pooled")
                except Exception:
                    pass

                transcript_strand = transcript.get_strand()
                contig_strand_token = "{}^{}".format(contig, transcript_strand)
                contig_strand_to_input_transcripts[contig_strand_token].append(
                    transcript
                )

    global _POST_PARSE_TRANSCRIPT_COUNTER
    _POST_PARSE_TRANSCRIPT_COUNTER = Transcript.trans_id_counter

    num_workers = cap_workers_by_memory(num_workers, args.worker_mem_GB, cpu_is_auto)

    for stranded_contig, gtf_text, unit_tracking_records in iter_merged_units(
        contig_strand_to_input_transcripts, genome_fasta_file, num_workers
    ):
        ofh.write(gtf_text)
        tracking_records.extend(unit_tracking_records)

    # Count-only gene models (pylib/CountedGenes.py), also as raw lines.
    if counted_gene_inputs:
        n_carried = _carry_forward_counted_genes(
            counted_gene_inputs, chr_restrict, strand_restrict, oversimplify_contigs,
            ofh, tracking_records,
        )
        logger.info(
            "-carried forward {} count-only gene model(s) VERBATIM, the union over the "
            "inputs".format(n_carried)
        )

    # Copied as RAW LINES, not parsed into Transcript objects and re-emitted. That
    # round trip is what corrupts these records -- it is how a model spanning
    # 1-16569 comes back spanning 1-16570 and loses its OVSIMP id -- and a byte copy
    # also preserves attributes this script has no model for, which is what "carry
    # the annotation forward" has to mean to be worth anything.
    if oversimplify_contigs:

        def _contig_records(path, contig):
            """The contig's non-comment gtf lines, honouring --contig if it was given."""
            out = []
            with open(path, "rt") as fh:
                for line in fh:
                    if line.startswith("#"):
                        continue
                    cols = line.rstrip("\n").split("\t")
                    if len(cols) < 7 or cols[0] != contig:
                        continue
                    if chr_restrict is not None and cols[0] != chr_restrict:
                        continue
                    if strand_restrict is not None and cols[6] != strand_restrict:
                        continue
                    out.append(line if line.endswith("\n") else line + "\n")
            return out

        for contig in sorted(oversimplify_contigs):
            # EVERY input is recorded, including the ones carrying nothing. An input
            # missing the contig entirely is the most important disagreement to
            # catch -- it is a cluster whose annotation would vanish -- and skipping
            # empties would let exactly that pass as agreement.
            per_input = []
            for gtf_file in gtf_list:
                try:
                    per_input.append((gtf_file, _contig_records(gtf_file, contig)))
                except OSError as _e:
                    exit(
                        "Error, could not read {} while carrying forward {}: {}".format(
                            gtf_file, contig, _e
                        )
                    )

            if all(not recs for _f, recs in per_input):
                # Not fatal: no input emitted anything there, which is consistent.
                # Loud because the same silence would cover a misspelled contig, and
                # the visible result of either is a contig simply missing from the
                # merged annotation.
                logger.warning(
                    "-NO records found for oversimplify contig {} in any of the {} "
                    "input gtf(s); it will be ABSENT from the merged gtf. Check the "
                    "contig spelling against the genome fasta".format(
                        contig, len(gtf_list)
                    )
                )
                continue

            # Compared as MULTISETS: identical records in a different order are
            # still identical annotations, and line order within a contig is not a
            # property any consumer of this file relies on.
            source_file, source_recs = per_input[0]
            source_key = Counter(source_recs)
            disagreeing = [
                (f, recs) for f, recs in per_input[1:] if Counter(recs) != source_key
            ]

            # FATAL. Copying from one input is sound only because they agree; once
            # they do not, emitting one of them anyway silently discards what the
            # others said, which is the same class of silent annotation loss this
            # whole bypass exists to prevent. There is no defensible way to pick.
            if disagreeing:
                detail = "; ".join(
                    "{} has {} record(s)".format(os.path.basename(f), len(recs))
                    for f, recs in [(source_file, source_recs)] + disagreeing
                )
                exit(
                    "Error, oversimplify contig {} is NOT identical across the merge "
                    "inputs: {}. An oversimplified contig is collapsed the same way in "
                    "every run, so its records must match everywhere; this means the "
                    "inputs were not all produced with --oversimplify naming {}. "
                    "Refusing to carry one input forward, because that would discard "
                    "the others silently.".format(contig, detail, contig)
                )

            for line in source_recs:
                ofh.write(line)

            # Provenance still has to be emitted. The tracking TSV below is a
            # declared workflow output (LRAA_final_gtf_tracking), and a merged gtf
            # whose tracking file omits a whole contig is the kind of gap nothing
            # downstream reports: the models are present, their lineage simply is
            # not. Built from the raw attribute column rather than a Transcript, so
            # the gtf copy stays a byte copy.
            #
            # merged id == source id here, because carrying forward means the record
            # was not renamed. That is the point of the option, and it makes these
            # rows the identity mapping rather than a translation.
            carried_tracking = 0
            for line in source_recs:
                cols = line.rstrip("\n").split("\t")
                if len(cols) < 9 or cols[2] != "transcript":
                    continue
                attrs = cols[8]
                tid_m = re.search(r'transcript_id\s+"([^"]*)"', attrs)
                gid_m = re.search(r'gene_id\s+"([^"]*)"', attrs)
                if tid_m is None:
                    continue
                tid = tid_m.group(1)
                gid = gid_m.group(1) if gid_m else ""
                tss_m = re.search(r'TSS\s+"([^"]*)"', attrs)
                polya_m = re.search(r'PolyA\s+"([^"]*)"', attrs)
                tracking_records.append(
                    {
                        "merged_transcript_id": tid,
                        "merged_gene_id": gid,
                        "contig": contig,
                        "strand": cols[6],
                        "source_gtf": os.path.basename(source_file),
                        "source_transcript_id": tid,
                        "source_has_TSS": 1
                        if (tss_m and tss_m.group(1).lower() == "true")
                        else 0,
                        "source_has_PolyA": 1
                        if (polya_m and polya_m.group(1).lower() == "true")
                        else 0,
                    }
                )
                carried_tracking += 1

            logger.info(
                "-carried forward {} record(s) VERBATIM for {} from {} ({} tracking "
                "row(s)); all {} input gtf(s) agreed".format(
                    len(source_recs),
                    contig,
                    os.path.basename(source_file),
                    carried_tracking,
                    len(per_input),
                )
            )

    logger.info("Done.")

    # Write tracking output next to the GTF
    try:
        tracking_path = output_gtf + ".tracking.tsv"
        with open(tracking_path, "wt") as tfh:
            header = [
                "merged_transcript_id",
                "merged_gene_id",
                "contig",
                "strand",
                "source_gtf",
                "source_transcript_id",
                "source_has_TSS",
                "source_has_PolyA",
            ]
            tfh.write("\t".join(header) + "\n")
            for rec in tracking_records:
                row = [
                    rec["merged_transcript_id"],
                    rec["merged_gene_id"],
                    rec["contig"],
                    rec["strand"],
                    rec["source_gtf"],
                    rec["source_transcript_id"],
                    str(rec["source_has_TSS"]),
                    str(rec["source_has_PolyA"]),
            # contribution_count removed
                ]
                tfh.write("\t".join(row) + "\n")
        logger.info(f"Wrote tracking file: {tracking_path}")
    except Exception as _e:
        logger.warning(f"Failed to write tracking TSV due to: {_e}")

    sys.exit(0)


if __name__ == "__main__":
    main()
