#!/usr/bin/env python3
"""Build the bundled count-only (immune) gene annotation for one organism.

The bundle is the subset of a reference annotation that LRAA's count-only immune genes
use (pylib/CountedGenes.py): every IG/TR gene and pseudogene, the other genes inside a
whole IG/TR locus span, and the MHC genes, with all their transcript and exon lines as
in the source (no counted_gene tag, so they are recognized as annotation and give locus
spans). LRAA uses it when a run has no annotation (de novo) and config
count_only_genes_gtf is unset.

The header records the source, the assembly, and the length of every contig the bundle
uses (LRAA checks the genome against resources/genome_builds/<build>/contig_lengths.tsv).

usage: build_count_only_genes_bundle.py --gtf gencode.v47.annotation.gtf
           --genome_fai GRCh38.fa.fai --organism human --assembly GRCh38
           --source "GENCODE v47" --output resources/genome_builds/human-GRCh38/immune_genes.gtf.gz
"""

import argparse
import gzip
import os
import sys

sys.path.insert(
    0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "pylib")
)
import CountedGenes  # noqa: E402
import LRAA_Globals  # noqa: E402


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--gtf", required=True)
    ap.add_argument("--genome_fai", required=True)
    ap.add_argument("--organism", required=True)
    ap.add_argument("--assembly", required=True)
    ap.add_argument("--source", required=True)
    ap.add_argument("--output", required=True)
    a = ap.parse_args()

    LRAA_Globals.config["organism"] = a.organism
    found = CountedGenes.scan_gtf(a.gtf, species=a.organism, extra=set())
    keys = set(found.genes)
    lengths = {}
    with open(a.genome_fai) as fh:
        for line in fh:
            f = line.split("\t")
            lengths[f[0]] = int(f[1])

    contigs = set()
    out_lines = []
    with CountedGenes._open(a.gtf) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9:
                continue
            gid = CountedGenes._attr(f[8], "gene_id")
            if (gid, f[0], f[6]) in keys:
                out_lines.append(line if line.endswith("\n") else line + "\n")
                contigs.add(f[0])
    missing = sorted(c for c in contigs if c not in lengths)
    if missing:
        sys.exit("contigs of the bundle missing from {}: {}".format(a.genome_fai, missing))

    with gzip.open(a.output, "wt") as ofh:
        ofh.write("#LRAA count_only_genes bundle\n")
        ofh.write("#organism\t{}\n#assembly\t{}\n#source\t{}\n".format(
            a.organism, a.assembly, a.source))
        for c in sorted(contigs):
            ofh.write("#contig_length\t{}\t{}\n".format(c, lengths[c]))
        ofh.writelines(out_lines)

    # the bundle must give the run exactly the mask and kinds of the full annotation
    again = CountedGenes.scan_gtf(a.output, species=a.organism, extra=set())
    if again.merged_spans() != found.merged_spans() or {
        k: v[2] for k, v in again.genes.items()
    } != {k: v[2] for k, v in found.genes.items()}:
        sys.exit("the bundle does not reproduce the full annotation's mask and kinds")
    print("{}: {} genes, {} lines, contigs {}".format(
        a.output, len(keys), len(out_lines), ",".join(sorted(contigs))))


if __name__ == "__main__":
    main()
