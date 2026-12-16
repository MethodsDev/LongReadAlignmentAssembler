#!/usr/bin/env python3

"""The cell-cluster file of the single-cell differential site usage workflow
(docs/single_cell_differential_usage.md: util/sc/site_read_support_to_sparse_matrix.py and the
util/sc/site_usage/ scripts it names), read one way everywhere.

Format: one cell per line, cell barcode <TAB> cluster label. The label may be a number (Seurat
clusters) or a name ("CD14_Mono"); it must consist of letters, digits, '_', '+' or '-', because
it becomes part of file names (<sample>.<cluster>.LRAA.quant-only.quant.expr in the workflow's
cluster quant tarball) and of the pseudo-replicate names. In outputs a cluster is named
Cluster_<label>.

A header line is allowed as the first line (after '#' comment lines). It is recognised when it
has one field (the 'x' header R's write.table() writes over row names), or when its barcode field
is a column name such as 'cell_barcode' / 'barcode' or its label field one such as 'cluster' /
'seurat_clusters', or when its label is not an integer while every other label is (a header over
Seurat cluster numbers). Every other line must hold exactly two fields: the workflow
(partition_bam_by_cell_cluster.py) skips other lines, so they would hold cells it never put in a
cluster. Problems stop the run with the line number instead of dropping cells silently.

Clusters sort numerically when their labels are integers, then by name with digit runs compared
as numbers (C2 before C10), byte order otherwise (site_usage_dexseq.R sorts the same way).
"""

import re

PREFIX = "Cluster_"
LABEL_RE = re.compile(r"^[A-Za-z0-9_+-]+$")
HEADER_BARCODE = {"", "x", "barcode", "barcodes", "cell_barcode", "cell_barcodes", "cell", "cells", "cb",
                  "cell_id", "cellid", "cell_name"}
HEADER_LABEL = {"cluster", "clusters", "cell_cluster", "cluster_id", "cluster_name", "seurat_clusters",
                "seurat_cluster", "ident", "idents", "label", "cell_type", "celltype"}


class ClusterFileError(SystemExit):
    pass


def _is_int(s):
    return s.lstrip("-").isdigit()


def read_cell_clusters(path):
    """(barcodes in file order, {barcode: label}) with bare labels (no Cluster_ prefix)."""
    rows = []  # (line number, fields)
    with open(path) as fh:
        for lineno, line in enumerate(fh, start=1):
            line = line.rstrip("\r\n")
            if not line.strip() or line.startswith("#"):
                continue
            rows.append((lineno, [x.strip().strip('"') for x in line.split("\t")]))
    if not rows:
        raise ClusterFileError(f"{path}: no cell -> cluster lines")

    first_no, first = rows[0]
    if len(first) == 1:
        rows = rows[1:]
    elif len(first) == 2:
        bc, lab = first
        rest_int = len(rows) > 1 and all(len(f) == 2 and _is_int(f[1]) for _, f in rows[1:])
        if bc.lower() in HEADER_BARCODE or lab.lower() in HEADER_LABEL or (not _is_int(lab) and rest_int):
            rows = rows[1:]

    barcodes, cluster_of = [], {}
    for lineno, f in rows:
        if len(f) != 2:
            raise ClusterFileError(
                f"{path} line {lineno}: expected 'cell_barcode<TAB>cluster', found {len(f)} tab-separated "
                f"field(s): {f[:4]}")
        bc, lab = f
        if not bc:
            raise ClusterFileError(f"{path} line {lineno}: empty cell barcode")
        if not LABEL_RE.match(lab):
            raise ClusterFileError(
                f"{path} line {lineno}: cluster label {lab!r} is not allowed: use letters, digits, '_', '+' "
                f"or '-' only (no spaces or dots), e.g. {re.sub(r'[^A-Za-z0-9_+-]+', '_', lab) or 'C1'!r}")
        if bc in cluster_of:
            if cluster_of[bc] != lab:
                raise ClusterFileError(f"{path} line {lineno}: barcode {bc} is in clusters {cluster_of[bc]} and {lab}")
            continue
        barcodes.append(bc)
        cluster_of[bc] = lab
    if not cluster_of:
        raise ClusterFileError(f"{path}: no cell -> cluster assignments read")
    return barcodes, cluster_of


def cluster_name(label):
    """bare label -> Cluster_<label>"""
    return PREFIX + str(label)


def cluster_label(name):
    """Cluster_<label> (or a bare label) -> bare label"""
    name = str(name)
    return name[len(PREFIX):] if name.startswith(PREFIX) else name


def natural_name(lab):
    """digit runs zero-padded to 20 places, so that names sort with their numbers in numeric order"""
    return re.sub(r"\d+", lambda m: m.group(0).zfill(20), lab)


def cluster_sort_key(x):
    """numeric labels first, in numeric order, then the rest by name (digit runs as numbers: C2 before
    C10); accepts Cluster_<label> or labels"""
    lab = cluster_label(x)
    return (0, int(lab), "") if _is_int(lab) else (1, 0, natural_name(lab).encode())


def read_named_cell_clusters(path):
    """(barcodes in file order, {barcode: Cluster_<label>})"""
    barcodes, cl = read_cell_clusters(path)
    return barcodes, {b: cluster_name(c) for b, c in cl.items()}


QUANT_MEMBER_RE = re.compile(r"\.([^./]+)\.LRAA[^/]*$")


def quant_member_cluster(member_name):
    """the cluster label of a cluster quant tarball member (<prefix>.<cluster>.LRAA...quant.expr), or None"""
    m = QUANT_MEMBER_RE.search(member_name)
    return m.group(1) if m else None


def check_quant_clusters(by_cluster, clusters, what="cluster quant tarball"):
    """stop when a cluster of the analysis has no quant.expr of its own in the tarball"""
    missing = sorted({cluster_label(c) for c in clusters} - set(by_cluster), key=cluster_sort_key)
    if missing:
        raise ClusterFileError(
            f"{what}: no <prefix>.<cluster>.LRAA...quant.expr member for cluster(s) {', '.join(missing)}; "
            f"members found for: {', '.join(sorted(by_cluster, key=cluster_sort_key)) or 'none'}. The cluster "
            f"labels must be those given to the workflow")
