#!/usr/bin/env python3

"""Check the site-usage test outputs against switches known from the full PBMC analysis.

Asserts what is robust at this scale (seven genes): which genes are tested and stable,
which pairwise switches are found and between which clusters, their size (to within
--tol), which site gains, and how each switch is classified (alternative terminal usage
vs a switch coupled with alternative splicing). It does not assert p-values or the
expression-based switch class: with seven genes, DEXSeq's dispersion trend and the
per-cluster site-read totals behind the switch class differ from the genome-wide run.
"""

import argparse
import sys

import pandas as pd

FAILURES = []


def check(cond, msg):
    print(("ok    " if cond else "FAIL  ") + msg)
    if not cond:
        FAILURES.append(msg)
    return cond


# (kind, gene, cluster pair, gained site, |delta| in the full analysis, splicing class, event type)
EXPECTED_EVENTS = [
    ("TSS", "SELENOH", ("Cluster_7", "Cluster_11"), "TSS:chr11:57741491:+", 0.70, "alt_terminal_usage", "tandem_TSS"),
    ("TSS", "EMP3", ("Cluster_0", "Cluster_13"), "TSS:chr19:48325357:+", 0.68, "alt_terminal_usage", "tandem_TSS"),
    ("TSS", "CIAO2A", ("Cluster_2", "Cluster_1"), "TSS:chr15:64093795:-", 0.75, "alt_terminal_usage", "tandem_TSS"),
    ("TSS", "AIF1", ("Cluster_7", "Cluster_1"), "TSS:chr6:31615242:+", 0.78, "alt_splicing:terminal_exon", "alt_first_exon"),
    ("PolyA", "ELOVL5", ("Cluster_6", "Cluster_1"), "PolyA:chr6:53267405:-", 0.45, "alt_splicing:terminal_exon",
     "intronic_PolyA"),
]

STABLE = {"TSS": ["SELENOH", "EMP3", "CIAO2A", "AIF1"], "PolyA": ["ELOVL5", "POLR2K", "CMPK1", "AIF1"]}


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--prefix", default="test")
    p.add_argument("--tol", type=float, default=0.05, help="allowed difference in |delta usage|")
    a = p.parse_args()
    dex = f"{a.prefix}.dexseq"

    # per-cell counts
    summ = dict(l.rstrip("\n").split("\t") for l in open(f"{a.prefix}.summary.tsv") if not l.startswith("count"))
    check(int(summ.get("TSS_ends_at_site", 0)) > 10000 and int(summ.get("PolyA_ends_at_site", 0)) > 5000,
          f"read ends counted at sites (TSS {summ.get('TSS_ends_at_site')}, PolyA {summ.get('PolyA_ends_at_site')})")

    split = pd.read_csv(f"{dex}.site_pairs.splicing.tsv", sep="\t")
    for kind, genes in STABLE.items():
        g = pd.read_csv(f"{dex}.{kind}.genes.tsv", sep="\t")
        for gene in genes:
            r = g[g.gene_symbol == gene]
            check(len(r) == 1 and bool(r.stable.iloc[0]),
                  f"{kind} {gene}: tested and stable ({int(r.n_seeds_significant.iloc[0]) if len(r) else 0}/5 seeds)")

    events = {k: pd.read_csv(f"{dex}.{k}.events.tsv", sep="\t", keep_default_na=False) for k in ("TSS", "PolyA")}
    for kind, gene, pair, gained, delta, sclass, etype in EXPECTED_EVENTS:
        e = events[kind]
        e = e[(e.gene_symbol == gene) & (e.cluster_A == pair[0]) & (e.cluster_B == pair[1])]
        label = f"{kind} {gene} {pair[0]}->{pair[1]}"
        if not check(len(e) == 1, f"{label}: switch event found"):
            continue
        e = e.iloc[0]
        check(e.gained_site == gained, f"{label}: gained site {e.gained_site} (expected {gained})")
        check(abs(float(e.abs_delta) - delta) <= a.tol,
              f"{label}: |delta usage| {float(e.abs_delta):.2f} (full analysis {delta:.2f})")
        check(e.event_type == etype, f"{label}: event type {e.event_type} (expected {etype})")
        s = split[(split.kind == kind) & (split.gene_key == e.gene_key) & (split.gained_site == e.gained_site)
                  & (split.lost_site == e.lost_site)]
        check(len(s) == 1 and s.splicing_class.iloc[0] == sclass,
              f"{label}: splicing class {s.splicing_class.iloc[0] if len(s) else None} (expected {sclass})")

    # site_events_to_isoforms.py: every pair of this test is decided by its reads, so the final class is the
    # read-based one; each expected event is described by two different isoforms of its gene
    final = pd.read_csv(f"{dex}.site_pairs.splicing.final.tsv", sep="\t", keep_default_na=False)
    check(len(final) == len(split) and (final.splicing_class == final.reads_class).all()
          and set(final.class_source) == {"reads"},
          f"final splicing classes: {len(final)} pairs, all decided by their reads")
    iso = {k: pd.read_csv(f"{dex}.{k}.events.isoforms.tsv", sep="\t", keep_default_na=False) for k in ("TSS", "PolyA")}
    for kind, gene, pair, gained, delta, sclass, etype in EXPECTED_EVENTS:
        e = iso[kind]
        e = e[(e.gene_symbol == gene) & (e.cluster_A == pair[0]) & (e.cluster_B == pair[1])]
        ok = len(e) == 1 and e.splicing_class.iloc[0] == sclass and e.gained_isoform.iloc[0] != "" \
            and e.lost_isoform.iloc[0] not in ("", e.gained_isoform.iloc[0]) \
            and e.gained_isoform.iloc[0] in e.gained_transcript_ids.iloc[0].split(",")
        check(ok, f"{kind} {gene} {pair[0]}->{pair[1]}: related to isoforms "
                  f"({e.gained_isoform.iloc[0] if len(e) else None} / {e.lost_isoform.iloc[0] if len(e) else None}), {sclass}")

    # showcase read tracks: only dominant switches are showcased (the gained site is the
    # gene's most-used site in cluster B, the lost site the most-used in cluster A). AIF1's
    # PolyA switch is a real site event that doesn't qualify: another PolyA site leads.
    m = pd.read_csv("read_tracks/manifest.tsv", sep="\t")
    expected = {"SELENOH.TSS.terminal_usage", "CIAO2A.TSS.terminal_usage", "EMP3.TSS.terminal_usage",
                "AIF1.TSS.alt_splicing"}
    check(set(m.tag) == expected, f"showcase (dominant switch) events {sorted(m.tag)} (expected {sorted(expected)})")
    for r in m.itertuples():
        reads = pd.read_csv(f"read_tracks/{r.tag}.reads.tsv", sep="\t")
        ends = pd.read_csv(f"read_tracks/{r.tag}.ends.tsv", sep="\t")
        check(reads.read_name.nunique() > 0 and ends.reads.sum() > 0,
              f"read tracks {r.tag}: {reads.read_name.nunique()} reads drawn, {ends.reads.sum()} read ends counted")

    # splice-pattern level, from workflow-style inputs (a bare-hash collapsed gtf, symbol-prefixed matrix ids)
    feats = pd.read_csv(f"{a.prefix}.SplicePattern.features.tsv", sep="\t")
    comp = feats[feats.competing]
    check(len(comp) > 0 and comp.in_sp_gtf.all(),
          f"SplicePattern: all {len(comp)} tested patterns found in the bare-hash collapsed gtf")
    sp = pd.read_csv(f"{dex}.SplicePattern.events.isoforms.tsv", sep="\t", keep_default_na=False)
    hc = sp[sp.high_confidence.astype(str) == "True"]
    for gene, pair, col, what in (("AIF1|chr6|+", {"Cluster_1", "Cluster_7"}, "TSS_differs", "a different first exon"),
                                  ("ELOVL5|chr6|-", {"Cluster_1", "Cluster_3"}, "PolyA_differs", "a different last exon")):
        hit = hc[(hc.gene_key == gene) & hc.apply(lambda r: {r.cluster_A, r.cluster_B} == pair, axis=1)]
        check(len(hit) > 0 and (hit[col].astype(str) == "True").all(),
              f"SplicePattern {gene} {sorted(pair)}: high-confidence switch between patterns with {what}")
    ok = all(i and i in t.split(",") for side in ("gained", "lost")
             for i, t in zip(sp[f"{side}_isoform"], sp[f"{side}_transcript_ids"]))
    check(len(sp) > 0 and ok, f"SplicePattern: each of {len(sp)} events names an isoform carrying each pattern")

    print(f"\n{len(FAILURES)} check(s) failed" if FAILURES else "\nall checks passed")
    sys.exit(1 if FAILURES else 0)


if __name__ == "__main__":
    main()
