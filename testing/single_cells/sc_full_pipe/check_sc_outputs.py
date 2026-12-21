#!/usr/bin/env python3
# Checks an LRAA.wdl single_cell run:
#   * the gene, isoform and splice-pattern cell matrices exist and share one barcode list;
#   * with clusters (Seurat, or --clusters <tsv> for a supplied table), the per-cluster
#     pseudobulk is a split of the one pooled quant: per isoform, the clusters' all_reads
#     sum to at most the pooled all_reads, and summed over everything the clusters plus
#     __unclustered__ hold the pooled total;
#   * with --clusters, the clusters split are the supplied table's, and neither the
#     empty-droplet filter nor Seurat ran;
#   * with --no_clusters, no clustering and no pseudobulk outputs.
#
# usage: check_sc_outputs.py <miniwdl -d dir> [--clusters <tsv> | --no_clusters]

import argparse, csv, glob, gzip, io, os, tarfile

parser = argparse.ArgumentParser()
parser.add_argument("outdir")
parser.add_argument("--clusters", default=None)
parser.add_argument("--no_clusters", action="store_true")
args = parser.parse_args()

run_dir = sorted(glob.glob(os.path.join(args.outdir, "*_LRAA_wf")))[-1]
out = os.path.join(run_dir, "out")


def maybe(name):
    hits = glob.glob(os.path.join(out, name, "*"))
    assert len(hits) <= 1, f"expected at most one {name} output, found {hits}"
    return hits[0] if hits else None


def one(name):
    path = maybe(name)
    assert path is not None, f"no {name} output"
    return path


def open_text(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def barcodes(name):
    with tarfile.open(one(name)) as tar:
        member = next(m for m in tar.getmembers() if m.name.endswith("barcodes.tsv.gz"))
        return gzip.decompress(tar.extractfile(member).read()).decode().split("\n")[:-1]


ref = barcodes("sc_gene_sparse_tar_gz")
for name in ("sc_isoform_sparse_tar_gz", "sc_splice_pattern_sparse_tar_gz"):
    assert barcodes(name) == ref, f"{name}: barcode list differs from the gene matrix"
print(f"matrices: {len(ref)} barcodes, gene / isoform / splice pattern")


def read_expr(fh):
    rows = [l for l in fh if not l.startswith("#")]
    return {r["transcript_id"]: float(r["all_reads"]) for r in csv.DictReader(rows, delimiter="\t")}


cluster_outputs = ("sc_cluster_exprs_tar", "sc_cluster_read_partition", "cluster_isoform_counts_matrix")
if args.no_clusters:
    present = [n for n in cluster_outputs + ("seurat_cluster_assignments",) if maybe(n)]
    assert not present, f"clustering outputs from a run without clustering: {present}"
    print("no clustering, no pseudobulk: as asked")
    raise SystemExit(0)

with open_text(one("mergedQuantExpr")) as fh:
    pooled = read_expr(fh)

clusters = {}
with tarfile.open(one("sc_cluster_exprs_tar")) as tar:
    for m in tar.getmembers():
        if m.isfile() and m.name.endswith(".quant.expr"):
            clusters[m.name] = read_expr(io.TextIOWrapper(tar.extractfile(m)))
assert clusters, "no per-cluster quant.expr in the tar"

# every quant.expr rounds all_reads to 1 decimal, so each cluster's value and the pooled
# one may each be off by 0.05
slack = 0.05 * (len(clusters) + 1) + 1e-6
over = []
for tid, total in pooled.items():
    split = sum(c.get(tid, 0.0) for c in clusters.values())
    if split > total + slack:
        over.append((tid, split, total))
extra = {t for c in clusters.values() for t in c} - set(pooled)
assert not extra, f"cluster pseudobulk holds isoforms the pooled quant lacks: {sorted(extra)[:5]}"
assert not over, f"clusters hold more reads than the pooled quant, e.g. {over[:3]}"

with open(one("sc_cluster_read_partition")) as fh:
    part = list(csv.DictReader((l for l in fh if not l.startswith("#")), delimiter="\t"))
total_split = sum(float(r["assigned_reads"]) for r in part)
total_pooled = sum(pooled.values())
# the partition totals are unrounded; the pooled quant.expr rounds each isoform's all_reads
assert abs(total_split - total_pooled) <= max(1.0, 0.05 * len(pooled)), \
    f"clusters + unclustered hold {total_split} reads, the pooled quant {total_pooled}"
named = {r["cluster"] for r in part} - {"__unclustered__"}
print(f"pseudobulk: {len(named)} clusters, {total_split:.1f} of {total_pooled:.1f} pooled reads "
      f"(incl. __unclustered__)")

if args.clusters:
    supplied = set()
    with open(args.clusters) as fh:
        for lineno, line in enumerate(fh, 1):
            vals = line.rstrip().split("\t")
            if len(vals) == 2 and not (lineno == 1 and vals == ["cell_barcode", "cluster"]):
                supplied.add(vals[1])
    assert named <= supplied, f"clusters split that the table does not name: {named - supplied}"
    ran = [n for n in ("seurat_cluster_assignments", "sc_good_cell_barcodes") if maybe(n)]
    assert not ran, f"supplied clusters, yet clustering steps ran: {ran}"
    print(f"supplied clusters: {len(named)} of {len(supplied)} with reads; Seurat and the filter skipped")
