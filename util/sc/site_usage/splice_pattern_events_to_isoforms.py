#!/usr/bin/env python3

"""Relate splice-pattern switch events to the LRAA isoforms that describe them.

Runs after annotate_feature_usage_events.py --kind SplicePattern. Each event's two features are
splice patterns (intron chains), and each pattern is carried by one or more LRAA isoforms that
differ only at their termini (the features table's transcript_ids; the events already list them as
gained_transcript_ids / lost_transcript_ids). This names, for each of the two patterns, the gene's
most expressed isoform carrying it (all_reads in the quantification; the gene's own models, i.e.
those whose gtf transcript id carries the gene's symbol, or every carrier if none is the gene's),
with its intron chain, as site_events_to_isoforms.py does for site events.

Output: the events with, at the end,
  gained_isoform, lost_isoform                  the most expressed isoform carrying each pattern
  gained_isoform_introns, lost_isoform_introns  their intron chains (chrom:(strand)[(lo, hi), ...])

Quantification: the pooled final quant.expr of the run (--quant; the single-cell workflow's
final_quant_expr), or the per-cluster quant.expr files summed (--cluster_quant_tar).
"""

import argparse
import os
import sys

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.realpath(__file__)))
from site_events_to_isoforms import IsoformChooser  # noqa: E402


def annotate(events, chooser):
    ev = events.copy()
    for side in ("gained", "lost"):
        top = [chooser.top_isoform(f, g) for f, g in zip(ev[f"{side}_feature"], ev.gene_symbol)]
        ev[f"{side}_isoform"] = top
        ev[f"{side}_isoform_introns"] = [chooser.introns_str.get(t, "") if t else "" for t in top]
    return ev


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--events", required=True, help="annotate_feature_usage_events.py --kind SplicePattern output")
    ap.add_argument("--features", required=True,
                    help="feature_counts_from_sparse_matrix.py --mode splice_pattern <prefix>.features.tsv")
    q = ap.add_mutually_exclusive_group(required=True)
    q.add_argument("--quant", help="the run's pooled final quant.expr (workflow output final_quant_expr)")
    q.add_argument("--cluster_quant_tar", help="the per-cluster quant.expr tarball, summed over clusters")
    ap.add_argument("--gtf", required=True, help="LRAA gtf with SYMBOL^ transcript ids")
    ap.add_argument("--output", required=True)
    a = ap.parse_args()

    chooser = IsoformChooser(a.features, a.gtf, a.quant, a.cluster_quant_tar)
    ev = pd.read_csv(a.events, sep="\t", dtype=str, keep_default_na=False)
    out = annotate(ev, chooser)
    out.to_csv(a.output, sep="\t", index=False)
    n = sum(bool(x) for x in out.gained_isoform) + sum(bool(x) for x in out.lost_isoform)
    print(f"{len(out)} SplicePattern events; {n} of {2 * len(out)} patterns with a quantified isoform", file=sys.stderr)


if __name__ == "__main__":
    main()
