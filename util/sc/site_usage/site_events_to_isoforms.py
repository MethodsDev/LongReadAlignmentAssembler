#!/usr/bin/env python3

"""Relate site-level switch events (alternative TSS / PolyA sites) to the LRAA isoforms that
describe them, and complete the splicing class of each site pair.

Runs after classify_site_pairs_by_splicing.py, which classes each (gene, gained site, lost site)
pair from the intron chains of the reads at the two sites. Where the reads cannot decide
(unresolved: too few reads from the outer site reach the inner site's terminal intron, typical of
long 3' UTRs; unspliced_site: the reads at the inner site are unspliced), the two sites are still
carried by LRAA isoforms. For those pairs this takes, at each site, the gene's most expressed
isoform carrying it (all_reads in the quantification; the gene's own models, i.e. those whose
gtf transcript id carries the gene's symbol, or every model carrying the site if none is the
gene's) and compares the two intron chains:

  same intron chain (or both single-exon)          -> alt_terminal_usage
  chains differ only next to the varying end       -> alt_splicing:terminal_exon
    (the 3' end for PolyA, the 5' end for TSS; also when one model is single-exon)
  chains differ further in                         -> alt_splicing:internal

When neither site has a model, or one model carries both sites, the read-based class stays.
Pairs the reads decided keep their class.

Output (--output): the splicing table with splicing_class set to the final class, and added
columns reads_class (the read-based class), class_source (reads | isoforms) and gained_isoform /
lost_isoform (the models compared; empty when the reads decided).

With --events KIND=<events.tsv> ... and --events_output_prefix P, each kind's events are also
written to P.<KIND>.events.isoforms.tsv with, after lost_site, the pair's final splicing_class,
and at the end:
  gained_transcript_ids, lost_transcript_ids   the gene's own LRAA isoforms carrying each site
                                               (all isoforms carrying it if none is the gene's)
  gained_isoform, lost_isoform                 the gene's most expressed isoform carrying each
                                               site (as above), for every event
  gained_isoform_introns, lost_isoform_introns their intron chains (chrom:(strand)[(lo, hi), ...])
A pair is looked up in either orientation.

Quantification: the pooled final quant.expr of the run (--quant; the single-cell workflow's
final_quant_expr), or the per-cluster quant.expr files summed (--cluster_quant_tar; clustered
cells only, so the most expressed isoform can differ where unclustered cells weigh in).

The site ids and transcript ids are those of prep_site_table.py's site table (bare LRAA ids; the
gtf gives each model's gene symbol through its SYMBOL^ transcript id).
"""

import argparse
import collections
import csv
import io
import re
import sys
import tarfile

import pandas as pd

UNDECIDED = {"unresolved", "unspliced_site"}


def model_symbols(gtf):
    """bare model id -> gene symbol, from the gtf's SYMBOL^<id> transcript ids"""
    sym = {}
    with open(gtf) as fh:
        for line in fh:
            f = line.split("\t")
            if len(f) > 8 and f[2] == "transcript":
                tid = f[8].split('transcript_id "', 1)[1].split('"', 1)[0]
                sym[tid.split("^")[-1]] = tid.split("^")[0]
    return sym


def parse_introns(s):
    """'chr1:(+)[(181731, 182528), ...]' -> ((181731, 182528), ...); '' or [] -> ()"""
    return tuple((int(a), int(b)) for a, b in re.findall(r"\((\d+), (\d+)\)", str(s)))


def relation(ia, ib, strand, kind):
    """splicing class of two intron chains whose sites differ at the kind's end"""
    if ia == ib:
        return "alt_terminal_usage"
    if not ia or not ib:
        return "alt_splicing:terminal_exon"
    # compare the chains from their constant end: PolyA varies at the 3' end, TSS at the 5' end
    three_prime_varies = kind == "PolyA"
    from_left = three_prime_varies == (strand == "+")  # the genomic left end is the constant one
    k = min(len(ia), len(ib)) - 1
    a, b = (ia[:k], ib[:k]) if from_left else (ia[len(ia) - k:], ib[len(ib) - k:])
    return "alt_splicing:terminal_exon" if a == b else "alt_splicing:internal"


def read_quant(quant=None, cluster_quant_tar=None):
    """transcript_id -> all_reads, and transcript_id -> introns string"""
    if quant:
        q = pd.read_csv(quant, sep="\t", comment="#", usecols=["transcript_id", "all_reads", "introns"])
        return dict(zip(q.transcript_id, q.all_reads.astype(float))), dict(zip(q.transcript_id, q.introns))
    reads, introns = collections.Counter(), {}
    with tarfile.open(cluster_quant_tar) as tf:
        for mem in tf.getmembers():
            if not mem.name.endswith("quant.expr"):
                continue
            rows = csv.DictReader((l for l in io.TextIOWrapper(tf.extractfile(mem)) if not l.startswith("#")),
                                  delimiter="\t")
            for r in rows:
                reads[r["transcript_id"]] += float(r["all_reads"])
                introns.setdefault(r["transcript_id"], r["introns"])
    return dict(reads), introns


class IsoformChooser:
    def __init__(self, sites_file, gtf, quant=None, cluster_quant_tar=None):
        self.sites = pd.read_csv(sites_file, sep="\t", usecols=["site_id", "strand", "transcript_ids"], dtype=str,
                                 keep_default_na=False).set_index("site_id")
        self.reads, introns = read_quant(quant, cluster_quant_tar)
        self.introns_str = introns
        self.chains = {t: parse_introns(s) for t, s in introns.items()}
        self.sym = model_symbols(gtf)

    def carriers(self, site, gene):
        """the gene's own isoforms carrying the site (every carrier if none is the gene's)"""
        ids = [t for t in self.sites.transcript_ids.get(site, "").split(",")]
        mine = [t for t in ids if self.sym.get(t) == gene]
        return mine or ids

    def top_isoform(self, site, gene):
        """the gene's most expressed isoform carrying the site ('' if none is quantified)"""
        ids = [t for t in self.sites.transcript_ids.get(site, "").split(",") if t in self.reads]
        mine = [t for t in ids if self.sym.get(t) == gene] or ids
        return max(mine, key=lambda t: (self.reads[t], t)) if mine else ""

    def strand(self, site):
        return self.sites.strand.get(site, "+")


def complete_classes(spl, ch):
    """the splicing table with final classes (see the module doc)"""
    reads_class, source, g_iso, l_iso, final = [], [], [], [], []
    for r in spl.itertuples(index=False):
        c = r.splicing_class
        reads_class.append(c)
        if c not in UNDECIDED:
            source.append("reads"); g_iso.append(""); l_iso.append(""); final.append(c)
            continue
        gi, li = ch.top_isoform(r.gained_site, r.gene_symbol), ch.top_isoform(r.lost_site, r.gene_symbol)
        if not gi or not li or gi == li:
            source.append("reads"); g_iso.append(gi); l_iso.append(li); final.append(c)
            continue
        source.append("isoforms"); g_iso.append(gi); l_iso.append(li)
        final.append(relation(ch.chains[gi], ch.chains[li], ch.strand(r.gained_site), r.kind))
    spl = spl.copy()
    spl["reads_class"] = reads_class
    spl["splicing_class"] = final
    spl["class_source"] = source
    spl["gained_isoform"] = g_iso
    spl["lost_isoform"] = l_iso
    return spl


def annotate_events(ev, kind, final, ch):
    """events of one kind with the pair's final class and the isoforms describing each site"""
    f = final[final.kind == kind]
    cls = {(g, frozenset((a, b))): c for g, a, b, c in
           f[["gene_key", "gained_site", "lost_site", "splicing_class"]].itertuples(index=False)}
    ev = ev.copy()
    ev.insert(ev.columns.get_loc("lost_site") + 1, "splicing_class",
              [cls.get((g, frozenset((a, b))), "") for g, a, b in ev[["gene_key", "gained_site", "lost_site"]].itertuples(index=False)])
    for side in ("gained", "lost"):
        ev[f"{side}_transcript_ids"] = [",".join(ch.carriers(s, g)) for s, g in zip(ev[f"{side}_site"], ev.gene_symbol)]
    for side in ("gained", "lost"):
        top = [ch.top_isoform(s, g) for s, g in zip(ev[f"{side}_site"], ev.gene_symbol)]
        ev[f"{side}_isoform"] = top
        ev[f"{side}_isoform_introns"] = [ch.introns_str.get(t, "") if t else "" for t in top]
    return ev


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--splicing", required=True, help="classify_site_pairs_by_splicing.py output")
    ap.add_argument("--sites", required=True, help="prep_site_table.py site table")
    q = ap.add_mutually_exclusive_group(required=True)
    q.add_argument("--quant", help="the run's pooled final quant.expr (workflow output final_quant_expr)")
    q.add_argument("--cluster_quant_tar", help="the per-cluster quant.expr tarball, summed over clusters")
    ap.add_argument("--gtf", required=True, help="LRAA gtf with SYMBOL^ transcript ids")
    ap.add_argument("--output", required=True, help="the splicing table with final classes")
    ap.add_argument("--events", nargs="+", default=[], metavar="KIND=FILE",
                    help="annotate_site_usage_events.py outputs to relate to isoforms, e.g. TSS=P.dexseq.TSS.events.tsv")
    ap.add_argument("--events_output_prefix", default=None,
                    help="write <prefix>.<KIND>.events.isoforms.tsv per --events file")
    a = ap.parse_args()
    if a.events and not a.events_output_prefix:
        ap.error("--events needs --events_output_prefix")

    spl = pd.read_csv(a.splicing, sep="\t", dtype=str, keep_default_na=False)
    ch = IsoformChooser(a.sites, a.gtf, a.quant, a.cluster_quant_tar)
    final = complete_classes(spl, ch)
    final.to_csv(a.output, sep="\t", index=False)
    n = int((final.class_source == "isoforms").sum())
    print(f"{len(final)} site pairs; {n} classed from their isoforms "
          f"({int(final.reads_class.isin(UNDECIDED).sum())} undecided by reads)", file=sys.stderr)

    for spec in a.events:
        kind, path = spec.split("=", 1)
        ev = pd.read_csv(path, sep="\t", low_memory=False)
        out = annotate_events(ev, kind, final, ch)
        fn = f"{a.events_output_prefix}.{kind}.events.isoforms.tsv"
        out.to_csv(fn, sep="\t", index=False)
        print(f"{kind}: {len(out)} events -> {fn}", file=sys.stderr)


if __name__ == "__main__":
    main()
