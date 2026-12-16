#!/usr/bin/env python3

"""String cluster labels: the test's clusters 0..13 renamed C0..C13 (make test_string_labels), both levels.

--relabel   writes the renamed cluster file and cluster quant tarball (members
            <prefix>.C<n>.LRAA.quant-only.quant.expr, as the workflow names them) into --outdir.
--compare   checks the string-label run against the integer run, cluster names mapped back. C<n> sort
            as <n> do (digit runs in names sort as numbers), so the cells are dealt into the same pseudo-replicates and the same pairs are
            tested in the same orientation:
            - the counts, splicing classes, isoforms, showcase events and read tracks must be identical
              (as sets of lines: tables sorted by cluster name list 13 before 7 but C7 before C13);
            - the DEXSeq tables must have the same rows and the same calls (stable genes, seeds
              significant, pairwise padj < 0.05, events and their high_confidence). Their statistics
              are compared without a tolerance; the largest relative difference is printed. With
              C0..C13 they are identical: DEXSeq orders its 'sample' factor by the pseudo-replicate
              names, and Cluster_C1.r1, Cluster_C10.r1, ... sort as Cluster_1.r1, Cluster_10.r1, ...
              do. Names that sort otherwise (CT00..CT13, tried 2026-12-15) gave the same calls with
              q-values up to about 1% apart.
"""

import argparse
import gzip
import io
import os
import re
import sys
import tarfile

import numpy as np
import pandas as pd


def name(n):
    return f"C{int(n)}"


def relabel(data, outdir):
    with open(os.path.join(data, "cell_clusters.tsv")) as fh, open(os.path.join(outdir, "cell_clusters.tsv"), "w") as out:
        out.write(fh.readline())  # header
        for line in fh:
            bc, cl = line.rstrip("\n").split("\t")
            out.write(f"{bc}\t{name(cl)}\n")
    with tarfile.open(os.path.join(data, "cluster_quant.tar.gz")) as tin, \
            tarfile.open(os.path.join(outdir, "cluster_quant.tar.gz"), "w:gz") as tout:
        for m in tin.getmembers():
            data_ = tin.extractfile(m).read() if m.isfile() else None
            m.name = re.sub(r"\.(\d+)\.LRAA", lambda x: f".{name(x.group(1))}.LRAA", m.name)
            tout.addfile(m, io.BytesIO(data_) if data_ is not None else None)


def back(text):
    """Cluster_C<n> -> Cluster_<n>; a bare C<n> column / value -> <n>"""
    text = re.sub(r"Cluster_C(\d+)(?![0-9])", lambda m: f"Cluster_{int(m.group(1))}", text)
    return re.sub(r"(?<![A-Za-z0-9_^])C(\d+)(?![0-9A-Za-z])", lambda m: str(int(m.group(1))), text)


def read(path):
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as fh:
        return fh.read()


def lines(path, sdir=None):
    text = back(read(os.path.join(sdir, path))) if sdir else read(path)
    head, *rows = text.splitlines()
    return head, sorted(rows)


def table(path, sdir=None):
    return pd.read_csv(io.StringIO(back(read(os.path.join(sdir, path))) if sdir else read(path)), sep="\t")


def compare_dexseq(f, sdir):
    """non-float columns (ids, clusters, counts, calls) equal; float columns reported; q/padj on the same side of 0.05"""
    a, b = table(f), table(f, sdir)
    if list(a.columns) != list(b.columns) or len(a) != len(b):
        return False, "columns or row count differ"
    keys = [c for c in a.columns if not pd.api.types.is_float_dtype(a[c])]
    a = a.sort_values(keys, kind="stable").reset_index(drop=True)
    b = b.sort_values(keys, kind="stable").reset_index(drop=True)
    if not a[keys].astype(str).equals(b[keys].astype(str)):
        return False, "rows or calls differ"
    worst = 0.0
    for c in a.columns:
        if c in keys:
            continue
        x, y = a[c].to_numpy(float), b[c].to_numpy(float)
        if not ((x < 0.05) == (y < 0.05)).all() and re.search(r"padj|qval|^q_|min_q|max_q", c):
            return False, f"{c}: a call at 0.05 differs"
        m = ~(np.isnan(x) & np.isnan(y))
        if (np.isnan(x) != np.isnan(y)).any():
            return False, f"{c}: NA in one run only"
        if m.any():
            worst = max(worst, float(np.max(np.abs(x[m] - y[m]) / np.maximum(np.abs(x[m]), 1e-300))))
    return True, f"same rows and calls; largest relative difference of a statistic {worst:.2g}"


def compare(prefix, sdir):
    exact = [f"{prefix}.site_counts.mtx.gz", f"{prefix}.barcodes.tsv.gz", f"{prefix}.ends_at_no_site.tsv",
             f"{prefix}.dexseq.site_pairs.splicing.tsv", f"{prefix}.dexseq.site_pairs.splicing.final.tsv",
             "read_tracks/events.tsv", "read_tracks/manifest.tsv"]
    dex = []
    for k in ("TSS", "PolyA"):
        exact += [f"support/{prefix}.{k}.cluster_counts.tsv", f"{prefix}.dexseq.{k}.cluster_usage.tsv.gz"]
        dex += [f"{prefix}.dexseq.{k}.{x}" for x in ("genes.tsv", "sites.tsv", "pairwise.tsv.gz", "events.tsv",
                                                      "events.isoforms.tsv")]
        dex += [f"{prefix}.dexseq.{k}.seed{s}.sites.tsv.gz" for s in range(1, 6)]
    # the splice-pattern level
    sp = f"{prefix}.SplicePattern"
    exact += [f"{sp}.features.tsv", f"{sp}.cluster_library.tsv", f"{sp}.site_counts.mtx.gz", f"{sp}.barcodes.tsv.gz",
              f"{prefix}.dexseq.SplicePattern.cluster_usage.tsv.gz"]
    dex += [f"{prefix}.dexseq.SplicePattern.{x}" for x in ("genes.tsv", "sites.tsv", "pairwise.tsv.gz", "events.tsv",
                                                            "events.isoforms.tsv")]
    dex += [f"{prefix}.dexseq.SplicePattern.seed{s}.sites.tsv.gz" for s in range(1, 6)]
    for t in pd.read_csv("read_tracks/manifest.tsv", sep="\t").tag:
        exact += [f"read_tracks/{t}.{x}.tsv" for x in ("reads", "ends", "totals")]
    bad = 0
    for f in exact:
        same = lines(f) == lines(f, sdir)
        print(("ok    " if same else "FAIL  ") + f"{f}: string-label run {'identical' if same else 'DIFFERS'} after renaming")
        bad += not same
    for f in dex:
        same, why = compare_dexseq(f, sdir)
        print(("ok    " if same else "FAIL  ") + f"{f}: {why}")
        bad += not same
    print(f"\n{bad} file(s) differ" if bad else "\nstring cluster labels: same counts, classes, isoforms and calls (largest DEXSeq statistic differences above)")
    sys.exit(1 if bad else 0)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--relabel", action="store_true")
    p.add_argument("--compare", action="store_true")
    p.add_argument("--data", default="data")
    p.add_argument("--outdir")
    p.add_argument("--prefix", default="test")
    p.add_argument("--string_dir", default="string_labels")
    a = p.parse_args()
    if a.relabel:
        relabel(a.data, a.outdir)
    if a.compare:
        compare(a.prefix, a.string_dir)


if __name__ == "__main__":
    main()
