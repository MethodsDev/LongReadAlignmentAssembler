"""Cell-cluster table for cell-type aware TSS / PolyA site pruning.

See LRAA_Globals.config["site_cell_clusters_tsv"]. The table is tab-delimited
barcode <tab> cluster, one cell per line; lines with fewer than two fields (a bare
header such as "x") and a first line naming its columns are skipped. The barcode is
matched to the one LRAA puts at the front of each read name (barcode^umi^name, see
Util_funcs.get_read_name_include_sc_encoding).
"""

import logging
import math
import os
from collections import defaultdict

import LRAA_Globals

logger = logging.getLogger(__name__)

_cache = {"path": None, "map": None}

# The full (unthinned) library bam: the cluster test counts reads and cells from it,
# not from the coverage-normalized splice-graph bam. Set by LRAA from --bam.
_full_bam = {"path": None}


def set_full_bam(path):
    _full_bam["path"] = path


def get_full_bam():
    return _full_bam["path"]

_HEADER_FIELDS = {"barcode", "cell_barcode", "cell", "cluster", "cell_cluster", "seurat_clusters"}


def load_barcode_clusters(path):
    """barcode -> cluster (str) from the table at path."""
    clusters = dict()
    with open(path) as fh:
        for n, line in enumerate(fh):
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 2:
                continue
            barcode, cluster = f[0].strip(), f[1].strip()
            if n == 0 and (barcode.lower() in _HEADER_FIELDS or cluster.lower() in _HEADER_FIELDS):
                continue
            if not barcode or not cluster:
                continue
            clusters[barcode] = cluster
    if not clusters:
        raise RuntimeError(f"site_cell_clusters_tsv {path}: no barcode <tab> cluster lines")
    return clusters


def get_barcode_clusters():
    """The configured barcode -> cluster map, or None when no table is configured."""
    path = LRAA_Globals.config.get("site_cell_clusters_tsv")
    if not path:
        return None
    path = os.path.abspath(path)
    if _cache["path"] != path:
        _cache["map"] = load_barcode_clusters(path)
        _cache["path"] = path
        logger.info(
            "cell-type aware site pruning: %d barcodes in %d clusters from %s",
            len(_cache["map"]),
            len(set(_cache["map"].values())),
            path,
        )
    return _cache["map"]


def barcode_of_read_name(read_name):
    """The cell barcode at the front of an LRAA read name, or None."""
    if "^" not in read_name:
        return None
    return read_name.split("^", 1)[0]


def check_match_rate(n_barcoded, n_matched, where):
    """Stop when the table and the reads evidently do not belong together."""
    min_frac = LRAA_Globals.config.get("site_cell_clusters_min_matched_frac", 0.2)
    if n_barcoded >= 1000 and n_matched < min_frac * n_barcoded:
        raise RuntimeError(
            "site_cell_clusters_tsv: only {} of {} barcoded reads on {} have a barcode "
            "in the cluster table (< {:.0%}); the table does not match this bam".format(
                n_matched, n_barcoded, where, min_frac
            )
        )


# Per cluster and read-end position, the counting loop keeps [weight, reads]: the
# depth-normalized weight (1/p per read, >= 1, what pooled support sums) and the raw
# number of reads, which is what a confidence bound must be computed on.
WEIGHT, READS = 0, 1


def new_cluster_counter():
    return defaultdict(lambda: defaultdict(lambda: [0.0, 0]))


def cluster_support_of(members, cluster_counter, idx=WEIGHT):
    """{cluster: summed count over the site's member positions} (non-zero only). A
    position holds a [weight, reads] list (or a bare number, taken as is)."""
    support = dict()
    for cluster, pos_counts in cluster_counter.items():
        tot = 0.0
        for p in members:
            v = pos_counts.get(p)
            if v is None:
                continue
            v = v[idx] if isinstance(v, (list, tuple)) else v
            if v:
                tot += v
        if tot > 0:
            support[cluster] = tot
    return support


def set_site_cluster_support(site, members, cluster_counter):
    site.cluster_support = cluster_support_of(members, cluster_counter, WEIGHT)
    site.cluster_reads = cluster_support_of(members, cluster_counter, READS)
    # the read-end positions the site groups: count_exact counts full-bam reads ending
    # within this span
    site.cluster_span = (min(members), max(members))


def _site_span(site):
    span = getattr(site, "cluster_span", None)
    if span is None:
        lend, rend = site.get_coords()[0:2]
        span = (lend, rend)
    return span


def count_exact(splice_graph, sites, kind):
    """Exact reads and distinct cells per cluster at each of `sites` (one component's
    sites of one kind, "TSS" or "PolyA"), from the full library bam (get_full_bam).

    The splice-graph counts come from the coverage-normalized bam, where a read at a
    deep position stands for up to hundreds: weighted counts estimate true counts but
    are imprecise there, and raw counts of the thinned reads understate deep sites (so a
    minor neighbour of a deep site looks large in every cluster). Counting the full bam
    at the few sites a cluster test needs avoids both, and gives the cells.

    A read counts at a site when its 5' end (TSS) or 3' end (PolyA) lies within the
    site's span, under the same rules as Splice_graph._populate_exon_coverage_and_
    extract_introns: Util_funcs.quant_discard_reason (strand, mapping quality,
    identity, ...), the graph pass's splice type (ME: spliced reads; SE: unspliced,
    after the SE encapsulation mask) and the end's soft-clip limit.

    Sets site.cluster_exact = {cluster: (reads, cells)}. Returns False (and sets
    nothing) when there is no full bam or no cluster table."""
    import pysam
    import Util_funcs
    from Pretty_alignment import Pretty_alignment

    bam_path = get_full_bam()
    clusters = get_barcode_clusters()
    if not bam_path or not clusters:
        return False

    contig_acc = splice_graph._contig_acc
    strand = splice_graph._contig_strand
    splice_type = getattr(splice_graph, "_restrict_splice_type", None)
    SE_mask = getattr(splice_graph, "_SE_read_encapsulation_mask", None)
    cfg = LRAA_Globals.config
    max_intron = int(cfg["max_intron_length"])
    min_mapq = int(cfg["min_mapping_quality"])
    min_per_id = cfg["min_per_id"]
    if kind == "TSS":
        max_clip = cfg["max_soft_clip_at_TSS"]
        use_lend = strand == "+"
    else:
        max_clip = cfg["max_soft_clip_at_PolyA"]
        use_lend = strand == "-"
    # the pretty alignment's span can differ from the pysam record's by joined short
    # gaps at the ends, so the cheap prefilter is padded and the exact test follows
    PAD = 10

    manager = None
    with pysam.AlignmentFile(bam_path, "rb") as bam:
        for site in sites:
            lend, rend = _site_span(site)
            kept = []
            for read in bam.fetch(contig_acc, max(0, lend - 1 - PAD), rend + PAD):
                end = read.reference_start + 1 if use_lend else read.reference_end
                if end is None or end < lend - PAD or end > rend + PAD:
                    continue
                if Util_funcs.quant_discard_reason(
                    read,
                    strand,
                    max_intron_length=max_intron,
                    min_mapping_quality=min_mapq,
                    min_per_id=min_per_id,
                ) is not None:
                    continue
                pa = Pretty_alignment.get_pretty_alignment(read)
                if splice_type == "ME" and not pa.has_introns():
                    continue
                if splice_type == "SE" and pa.has_introns():
                    continue
                a_lend, a_rend = pa.get_alignment_span()
                pos = a_lend if use_lend else a_rend
                clip = pa.left_soft_clipping if use_lend else pa.right_soft_clipping
                if pos < lend or pos > rend or clip > max_clip:
                    continue
                pa.lighten()  # drops the pysam record; a deep site holds many
                kept.append(pa)
            if splice_type == "SE" and SE_mask is not None and kept:
                if manager is None:
                    from Pretty_alignment_manager import Pretty_alignment_manager

                    manager = Pretty_alignment_manager(splice_graph)
                kept = manager.apply_SE_read_encapsulation_mask(kept, SE_mask)
            reads = defaultdict(int)
            cells = defaultdict(set)
            for pa in kept:
                barcode = barcode_of_read_name(pa.get_read_name())
                cluster = clusters.get(barcode) if barcode is not None else None
                if cluster is None:
                    continue
                reads[cluster] += 1
                cells[cluster].add(barcode)
            site.cluster_exact = {c: (reads[c], len(cells[c])) for c in reads}
    return True


def wilson_lower_bound(n, N, z):
    """One-sided lower confidence bound of the proportion n / N (Wilson score)."""
    if N <= 0:
        return 0.0
    p = min(1.0, n / N)
    if z <= 0:
        return p
    d = 1 + z * z / N
    c = p + z * z / (2 * N)
    r = z * math.sqrt(p * (1 - p) / N + z * z / (4 * N * N))
    return (c - r) / d


def wilson_upper_bound(n, N, z):
    """One-sided upper confidence bound of the proportion n / N (Wilson score)."""
    if N <= 0:
        return 1.0
    return 1.0 - wilson_lower_bound(max(0.0, N - n), N, z)


def site_cluster_passes(n, N, n_rest, N_rest, min_frac, z, min_dshare):
    """The site test in one cluster: the site holds n of the cluster's N site reads in
    the gene and n_rest of the remaining clustered cells' N_rest. It passes when its
    share in the cluster reaches min_frac with confidence (Wilson lower bound at z), is
    at least min_dshare above its share in the remaining cells, and the bounds separate
    (cluster lower > rest upper), as the intron guarantee judges introns."""
    if N <= 0 or N_rest <= 0:
        return False
    lo_c = wilson_lower_bound(n, N, z)
    if lo_c < min_frac:
        return False
    share_c = min(1.0, n / N)
    share_r = min(1.0, max(0.0, n_rest) / N_rest)
    if share_c - share_r < min_dshare:
        return False
    return lo_c > wilson_upper_bound(max(0.0, n_rest), N_rest, z)


def kept_by_clusters(site, sites, min_frac, min_reads, z=None):
    """Clusters in which `site` is cluster-specific: within the cluster's reads it holds
    >= min_frac of the gene's site reads (over `sites`, the component's sites of the
    same kind) with confidence, and clearly more than within the remaining clustered
    cells (site_cluster_passes; site_cell_clusters_min_dshare). On raw read counts n of
    N, with n >= min_reads.

    The bound alone does not stop chance: with 14 clusters a site a little under the
    fraction everywhere passes in some cluster by sampling alone, and shuffled cell
    labels kept about half as many sites as the real ones (chr19, PBMC). Comparing the
    cluster with the rest asks for what the rescue is for: a site used in one cell type
    and diluted by the others."""
    cfg = LRAA_Globals.config
    if z is None:
        z = cfg.get("site_cell_clusters_min_confidence_z", 3.09)
    min_dshare = cfg.get("site_cell_clusters_min_dshare", 0.2)
    exact = getattr(site, "cluster_exact", None)
    if exact is not None:
        # exact full-bam counts (count_exact): also needs min_cells distinct cells in
        # the cluster, since one cell's reads are not independent evidence
        min_cells = cfg.get("site_cell_clusters_min_cells", 5)
        own = {c: nc[0] for c, nc in exact.items()}
        cells = {c: nc[1] for c, nc in exact.items()}
        tot = defaultdict(float)
        for s in sites:
            for c, (n, _) in (getattr(s, "cluster_exact", None) or {}).items():
                tot[c] += n
    else:
        own = getattr(site, "cluster_reads", None)
        if own is None:  # supports set without raw counts (tests, older callers)
            own = getattr(site, "cluster_support", None)
            attr = "cluster_support"
        else:
            attr = "cluster_reads"
        cells = None
        tot = defaultdict(float)
        for s in sites:
            for c, n in (getattr(s, attr, None) or {}).items():
                tot[c] += n
    if not own:
        return []
    n_all = sum(own.values())
    N_all = sum(tot.values())
    kept = []
    for cluster, n in own.items():
        if n < min_reads:
            continue
        if cells is not None and cells[cluster] < min_cells:
            continue
        N = tot.get(cluster, 0.0)
        if site_cluster_passes(n, N, n_all - n, N_all - N, min_frac, z, min_dshare):
            kept.append(cluster)
    return sorted(kept, key=lambda c: (len(c), c))


# --- cell-type aware isoform reprieve (isoform_cell_clusters_reprieve) ---------------


def mp_cluster_tally(mp, clusters, cache):
    """{cluster: [reads, weight, weight^2, set(barcodes)]} over one multipath's reads;
    cached by multipath (its reads do not change between filtering rounds)."""
    key = id(mp)
    t = cache.get(key)
    if t is not None:
        return t
    t = dict()
    store = getattr(LRAA_Globals, "READ_NAME_STORE", None)
    for rid in mp.get_read_ids():
        name = store.get_name(int(rid)) if store is not None else None
        barcode = barcode_of_read_name(name) if name else None
        cluster = clusters.get(barcode) if barcode is not None else None
        if cluster is None:
            continue
        w = LRAA_Globals.read_weight_for_id(rid)
        v = t.setdefault(cluster, [0, 0.0, 0.0, set()])
        v[0] += 1
        v[1] += w
        v[2] += w * w
        v[3].add(barcode)
    cache[key] = t
    return t


def gene_cluster_totals(frac_read_assignments, clusters, cache):
    """{cluster: [reads, weight, weight^2]} over all of a gene's reads (every multipath
    any of its isoforms can take, once)."""
    tot = dict()
    seen = set()
    for mp_to_frac in frac_read_assignments.values():
        for mp in mp_to_frac:
            if id(mp) in seen:
                continue
            seen.add(id(mp))
            for c, v in mp_cluster_tally(mp, clusters, cache).items():
                g = tot.setdefault(c, [0, 0.0, 0.0])
                g[0] += v[0]
                g[1] += v[1]
                g[2] += v[2]
    return tot


def isoform_unique_cluster_support(transcript_id, frac_read_assignments, n_compat, clusters, cache):
    """{cluster: (reads, weight, cells)} over the reads that can be assigned ONLY to this
    isoform (n_compat == 1, as TranscriptFiltering counts unique reads)."""
    own = dict()
    for mp in frac_read_assignments[transcript_id]:
        if n_compat[mp] != 1:
            continue
        for c, v in mp_cluster_tally(mp, clusters, cache).items():
            o = own.setdefault(c, [0, 0.0, set()])
            o[0] += v[0]
            o[1] += v[1]
            o[2] |= v[3]
    return {c: (o[0], o[1], len(o[2])) for c, o in own.items()}


def isoform_kept_by_clusters(own, gene_tot, pooled_share, min_frac):
    """Clusters in which an isoform cut for low pooled share is well supported:
    >= isoform_cell_clusters_min_reads unique reads from >= isoform_cell_clusters_min_cells
    cells, a weighted unique share of the cluster's gene reads whose Wilson lower bound
    (z = site_cell_clusters_min_confidence_z) is >= min_frac, and that share >=
    isoform_cell_clusters_min_enrichment x the pooled share.
    With isoform_cell_clusters_require_above_rest, that lower bound must also lie above
    the Wilson upper bound of the isoform's share in the remaining clustered cells, as
    site_cluster_passes and the intron guarantee require: the ratio alone can be
    sampling noise.

    The share is weighted (unbiased under coverage normalization, like the pooled
    rule's); the bound's sample size is the weights' effective size, (sum w)^2 / sum w^2
    over the cluster's gene reads, since a heavily weighted read is one observation."""
    cfg = LRAA_Globals.config
    min_reads = cfg.get("isoform_cell_clusters_min_reads", 5)
    min_cells = cfg.get("isoform_cell_clusters_min_cells", 5)
    enrich = cfg.get("isoform_cell_clusters_min_enrichment", 2.0)
    z = cfg.get("site_cell_clusters_min_confidence_z", 3.09)
    above_rest = cfg.get("isoform_cell_clusters_require_above_rest", True)
    own_w = sum(o[1] for o in own.values())
    tot_w = sum(g[1] for g in gene_tot.values())
    tot_w2 = sum(g[2] for g in gene_tot.values())
    kept = []
    for c, (n, w, cells) in own.items():
        if n < min_reads or cells < min_cells:
            continue
        g = gene_tot.get(c)
        if not g or g[1] <= 0 or g[2] <= 0:
            continue
        share = w / g[1]
        n_eff = g[1] * g[1] / g[2]
        if share < enrich * pooled_share:
            continue
        lower = wilson_lower_bound(share * n_eff, n_eff, z)
        if lower < min_frac:
            continue
        if above_rest:
            rest_w, rest_w2 = tot_w - g[1], tot_w2 - g[2]
            if rest_w <= 0 or rest_w2 <= 0:
                continue  # no other cells to compare with
            rest_eff = rest_w * rest_w / rest_w2
            rest_share = min(1.0, max(0.0, own_w - w) / rest_w)
            if lower <= wilson_upper_bound(rest_share * rest_eff, rest_eff, z):
                continue
        kept.append(c)
    return sorted(kept, key=lambda c: (len(c), c))
