"""Cell-type specific introns: keep the best isoform carrying each one.

intron_cell_clusters_guarantee (with the site_cell_clusters_tsv barcode -> cluster
table). After the draft quant, each intron's usage is compared between each cell
cluster and the remaining cells, as a PSI against the introns that share its donor or
acceptor (the competitors a splicing switch chooses between). An intron used much more
in some cluster is flagged. After the isoform filters, the best pre-filter model that
carries a flagged intron is put back if the filters removed it, so a cell-type specific
junction is not lost, or left only to fragments.

Counting uses the draft quant's multipaths (the coverage-normalized reads with their
weights). Shares are weighted; confidence bounds use the weights' effective sample
size, (sum w)^2 / sum w^2, as the isoform reprieve does (SiteClusters).
"""

import logging
import math
from collections import defaultdict

import LRAA_Globals
import SiteClusters

logger = logging.getLogger(__name__)

# per cluster: [reads, weight, weight^2, set(barcodes)]
READS, WEIGHT, WEIGHT2, CELLS = 0, 1, 2, 3


def wilson_upper_bound(n, N, z):
    """One-sided upper confidence bound of the proportion n / N (Wilson score)."""
    if N <= 0:
        return 1.0
    return 1.0 - SiteClusters.wilson_lower_bound(max(0.0, N - n), N, z)


def mp_introns(mp, splice_graph):
    """The (lend, rend) introns along a multipath's path."""
    out = []
    for node_id in mp.get_simple_path():
        if isinstance(node_id, str) and node_id.startswith("I:"):
            out.append(tuple(splice_graph.get_node_obj_via_id(node_id).get_coords()))
    return out


def _add_tally(acc, tally):
    for c, v in tally.items():
        a = acc.setdefault(c, [0, 0.0, 0.0, set()])
        a[READS] += v[0]
        a[WEIGHT] += v[1]
        a[WEIGHT2] += v[2]
        a[CELLS] |= v[3]


def _totals(acc):
    t = [0, 0.0, 0.0]
    for v in acc.values():
        t[0] += v[READS]
        t[1] += v[WEIGHT]
        t[2] += v[WEIGHT2]
    return t


def judge_intron_in_cluster(n_c, d_c, n_tot, d_tot, cfg=None):
    """(flag, psi_c, psi_rest, lo_c, hi_rest) for one intron in one cluster.

    n_c, d_c: [reads, weight, weight^2, cells] of the cluster's reads that carry the
    intron (n) and that carry the intron or a competitor (d); n_tot, d_tot: the same
    [reads, weight, weight^2] over all clustered cells. Flagged when the cluster has
    >= intron_cell_clusters_min_reads reads from >= intron_cell_clusters_min_cells
    cells on the intron, its PSI exceeds the remaining cells' by >=
    intron_cell_clusters_min_dpsi, and the Wilson bounds (z =
    site_cell_clusters_min_confidence_z) separate: cluster lower > rest upper."""
    cfg = cfg if cfg is not None else LRAA_Globals.config
    min_reads = cfg.get("intron_cell_clusters_min_reads", 5)
    min_cells = cfg.get("intron_cell_clusters_min_cells", 5)
    min_dpsi = cfg.get("intron_cell_clusters_min_dpsi", 0.2)
    z = cfg.get("site_cell_clusters_min_confidence_z", 3.09)
    none = (False, None, None, None, None)
    if n_c[READS] < min_reads or len(n_c[CELLS]) < min_cells:
        return none
    if d_c[WEIGHT] <= 0 or d_c[WEIGHT2] <= 0:
        return none
    dw_r = d_tot[1] - d_c[WEIGHT]
    dw2_r = d_tot[2] - d_c[WEIGHT2]
    nw_r = n_tot[1] - n_c[WEIGHT]
    if dw_r <= 1e-9 or dw2_r <= 1e-9:
        return none
    psi_c = n_c[WEIGHT] / d_c[WEIGHT]
    psi_r = max(0.0, nw_r) / dw_r
    neff_c = d_c[WEIGHT] ** 2 / d_c[WEIGHT2]
    neff_r = dw_r ** 2 / dw2_r
    lo_c = SiteClusters.wilson_lower_bound(psi_c * neff_c, neff_c, z)
    hi_r = wilson_upper_bound(psi_r * neff_r, neff_r, z)
    flag = (psi_c - psi_r) >= min_dpsi and lo_c > hi_r
    return (flag, psi_c, psi_r, lo_c, hi_r)


def flag_cell_type_introns(mp_counter, splice_graph, clusters, contig_acc, contig_strand):
    """({(lend, rend): [clusters]}, {(lend, rend): [multipaths carrying it]}) for the
    introns used much more in some cell cluster than in the remaining cells
    (judge_intron_in_cluster), from the draft multipaths."""
    cache = dict()
    intron_mps = defaultdict(list)
    for pair in mp_counter.get_all_MultiPathCountPairs():
        mp, _ = pair.get_multipath_and_count()
        for intron in set(mp_introns(mp, splice_graph)):
            intron_mps[intron].append(mp)
    by_lend = defaultdict(set)
    by_rend = defaultdict(set)
    for lend, rend in intron_mps:
        by_lend[lend].add((lend, rend))
        by_rend[rend].add((lend, rend))

    eval_log = LRAA_Globals.config.get("site_cell_clusters_eval_log", False)
    flagged = dict()
    n_tested = 0
    for intron, mps in intron_mps.items():
        competitors = (by_lend[intron[0]] | by_rend[intron[1]]) - {intron}
        if not competitors:
            continue  # nothing to switch with: a PSI of 1 everywhere
        n_acc = dict()
        for mp in mps:
            _add_tally(n_acc, SiteClusters.mp_cluster_tally(mp, clusters, cache))
        d_acc = dict()
        seen = set()
        for other in [intron] + sorted(competitors):
            for mp in intron_mps[other]:
                if id(mp) in seen:
                    continue
                seen.add(id(mp))
                _add_tally(d_acc, SiteClusters.mp_cluster_tally(mp, clusters, cache))
        n_tot, d_tot = _totals(n_acc), _totals(d_acc)
        n_tested += 1
        for c in sorted(n_acc, key=lambda x: (len(x), x)):
            flag, psi_c, psi_r, lo_c, hi_r = judge_intron_in_cluster(
                n_acc[c], d_acc[c], n_tot, d_tot
            )
            if psi_c is None:
                continue
            if flag:
                flagged.setdefault(intron, []).append(c)
            if eval_log and psi_c - psi_r >= 0.1:
                logger.info(
                    "INTRON_CLUSTER_EVAL\t%s%s\t%d-%d\t%s\t%d\t%d\t%d\t%.3f\t%.3f\t%.3f\t%.3f\t%s",
                    contig_acc, contig_strand, intron[0], intron[1], c,
                    n_acc[c][READS], len(n_acc[c][CELLS]), d_acc[c][READS],
                    psi_c, psi_r, lo_c, hi_r, "FLAG" if flag else "-",
                )
    logger.info(
        f"[{contig_acc}{contig_strand}] cell-type specific introns: {len(flagged)} flagged "
        f"of {n_tested} introns with competitors"
    )
    return flagged, {i: intron_mps[i] for i in flagged}


def _cluster_reads(mps, clusters, wanted, cache):
    n = 0
    for mp in mps:
        tally = SiteClusters.mp_cluster_tally(mp, clusters, cache)
        n += sum(tally[c][0] for c in wanted if c in tally)
    return n


def restore_best_carriers(
    final_transcripts, prefilter_transcripts, flagged, intron_mps, frac_read_assignments,
    clusters, contig_acc, contig_strand,
):
    """Make each flagged intron's reads from its enriched clusters explainable by a kept
    model. Reads carrying the intron that no kept model is compatible with (draft quant
    compatibility) are 'unexplained'; when >= intron_cell_clusters_min_carrier_reads of
    them come from the enriched clusters, and they are >=
    intron_cell_clusters_min_unexplained_frac of the intron's reads from those clusters,
    the best pre-filter carrier is put back: among
    carriers compatible with >= that many of those reads, full length (TSS and PolyA)
    first, then the most such reads, then all draft reads. Restored models are tagged
    cell_type_intron_kept. Returns the list with them appended."""
    import Transcript as TranscriptModule

    min_carrier = LRAA_Globals.config.get("intron_cell_clusters_min_carrier_reads", 3)
    min_unexpl_frac = LRAA_Globals.config.get("intron_cell_clusters_min_unexplained_frac", 0.25)
    cache = dict()
    compat = defaultdict(set)  # id(mp) -> transcript ids compatible with it
    for tid, mp_to_frac in frac_read_assignments.items():
        for mp in mp_to_frac:
            compat[id(mp)].add(tid)
    kept_ids = {t.get_transcript_id() for t in final_transcripts}
    carriers = defaultdict(list)
    for t in prefilter_transcripts:
        if t.has_introns():
            for intron in t.get_introns():
                if intron in flagged:
                    carriers[intron].append(t)
    out = list(final_transcripts)
    n_explained = n_restored = n_weak = n_no_carrier = 0
    for intron in sorted(flagged):
        wanted = flagged[intron]
        all_mps = intron_mps.get(intron, [])
        unexplained = [m for m in all_mps if not (compat[id(m)] & kept_ids)]
        n_unexpl = _cluster_reads(unexplained, clusters, wanted, cache)
        n_all = _cluster_reads(all_mps, clusters, wanted, cache)
        if n_unexpl < min_carrier or n_unexpl < min_unexpl_frac * n_all:
            n_explained += 1
            continue
        scored = []
        for t in carriers.get(intron, []):
            if t.get_transcript_id() in kept_ids:
                continue
            tid = t.get_transcript_id()
            own = _cluster_reads(
                [m for m in unexplained if tid in compat[id(m)]], clusters, wanted, cache
            )
            if own < min_carrier:
                continue
            reads = sum(
                frac * mp.get_read_count()
                for mp, frac in frac_read_assignments.get(tid, {}).items()
            )
            key = (bool(t.has_TSS() and t.has_PolyA()), own, reads)
            scored.append((key, TranscriptModule.Transcript.structural_sort_key(t), t))
        if not scored:
            if carriers.get(intron):
                n_weak += 1
            else:
                n_no_carrier += 1
            continue
        scored.sort(key=lambda x: (x[0], x[1]))
        (full, own, _), _, best = scored[-1]
        best.record_cell_type_intron(intron, wanted)
        out.append(best)
        kept_ids.add(best.get_transcript_id())
        n_restored += 1
        logger.info(
            f"[{contig_acc}{contig_strand}] cell-type intron {intron[0]}-{intron[1]} "
            f"(clusters {','.join(wanted)}): restored {best.get_transcript_id()} "
            f"(explains {own} of the {n_unexpl} unexplained of {n_all} reads from those "
            f"clusters{'; full length' if full else ''})"
        )
    logger.info(
        f"[{contig_acc}{contig_strand}] cell-type intron guarantee: {len(flagged)} flagged, "
        f"already explained by kept models {n_explained}, restored {n_restored}, "
        f"no carrier with enough of the reads {n_weak}, no pre-filter carrier {n_no_carrier}"
    )
    return out
