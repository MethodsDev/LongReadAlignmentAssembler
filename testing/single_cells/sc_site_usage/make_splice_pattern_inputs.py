#!/usr/bin/env python3

"""Test inputs for the splice-pattern level, made as the single-cell workflow makes its outputs.

The test data hold the per-read assignments (data/tracking.tsv.gz) and the models with gene symbols
(data/models.gtf), not the workflow's splice-pattern files. The Makefile builds the cells x splice
patterns matrix from the tracking with LRAA's singlecell_tracking_to_sparse_matrix.py and collapses
the models by splice pattern with LRAA's collapse_LRAA_GTF_by_splice_pattern.py; this script does
the two steps around them that the workflow does with the run's own files:

--plain_gtf   models.gtf without the SYMBOL^ prefixes: the workflow collapses the final gtf before
              gene symbols are added, so final_splice_pattern_collapsed_gtf has bare hash ids.
--symbols     adds the gene symbols to the matrix's splice-pattern ids (SYMBOL^hash, from the
              gene_trans_map's new_transcript_splice_hash_code), as incorporate_gene_symbols_in_sc_features.py
              does, and tars the matrix directory as incl_gene_symbols_splice_pattern_sparse_tar_gz.
"""

import argparse
import gzip
import os
import re
import shutil
import tarfile

import pandas as pd


def plain_gtf(gtf, out):
    with open(gtf) as fh, open(out, "w") as o:
        for line in fh:
            o.write(re.sub(r'"[^"^\t]+\^', '"', line))


def add_symbols(sparse_dir, gene_trans_map, out_tgz):
    m = pd.read_csv(gene_trans_map, sep="\t", dtype=str)
    new = dict(zip(m.transcript_splice_hash_code, m.new_transcript_splice_hash_code))
    name = os.path.basename(out_tgz).replace(".tar.gz", "")
    tmp = os.path.join(os.path.dirname(os.path.abspath(out_tgz)), name)
    shutil.rmtree(tmp, ignore_errors=True)
    os.makedirs(tmp)
    for f in ("barcodes.tsv.gz", "matrix.mtx.gz"):
        shutil.copy(os.path.join(sparse_dir, f), tmp)
    with gzip.open(os.path.join(sparse_dir, "features.tsv.gz"), "rt") as fh, \
            gzip.open(os.path.join(tmp, "features.tsv.gz"), "wt") as o:
        for line in fh:
            h = line.rstrip("\n")
            o.write(new.get(h, h) + "\n")
    with tarfile.open(out_tgz, "w:gz") as tf:
        tf.add(tmp, arcname=name)
    shutil.rmtree(tmp)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--plain_gtf", nargs=2, metavar=("GTF", "OUT"))
    ap.add_argument("--symbols", nargs=3, metavar=("SPARSE_DIR", "GENE_TRANS_MAP", "OUT_TAR_GZ"))
    a = ap.parse_args()
    if a.plain_gtf:
        plain_gtf(*a.plain_gtf)
    if a.symbols:
        add_symbols(*a.symbols)


if __name__ == "__main__":
    main()
