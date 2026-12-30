#!/usr/bin/env python3
"""Checks for testing/malat1_unspliced (README.md). Coordinates are the minigenomes':
GRCh38 chr11 = local + 65,480,000 (MALAT1) or + 65,418,000 (NEAT1).
usage: check_malat1.py <case> <run_dir>"""

import csv
import glob
import re
import sys

case, run = sys.argv[1:]

# the capped start, the annotated 3' end (GENCODE v39), the least share of the gene's reads its
# single-exon models from the start must hold, the least number of reads counted
if case.startswith("neat1"):
    START, END, MIN_SHARE, MIN_READS = 4798, 27213, 0.2, 9000
elif case == "k562":
    START, END, MIN_SHARE, MIN_READS = 19045, 26516, 0.7, 45000
else:
    START, END, MIN_SHARE, MIN_READS = 19045, 26516, 0.85, 45000
fails = []


def check(ok, msg):
    print(("ok:   " if ok else "FAIL: ") + f"{case}: {msg}")
    if not ok:
        fails.append(msg)


def one(pattern):
    hits = [h for h in glob.glob(f"{run}/{pattern}") if "collapsed" not in h]
    if len(hits) != 1:
        sys.exit(f"FAIL: {case}: expected one {pattern}, found {hits}")
    return hits[0]


models = {}
for line in open(one("out.LRAA.*.gtf")):
    f = line.rstrip("\n").split("\t")
    if len(f) > 8 and f[2] in ("transcript", "exon"):
        tid = re.search(r'transcript_id "([^"]+)"', f[8])[1]
        m = models.setdefault(tid, {"exons": [], "strand": f[6], "attrs": {}})
        if f[2] == "exon":
            m["exons"].append((int(f[3]), int(f[4])))
        else:
            m["attrs"] = dict(re.findall(r'(\w+) "([^"]*)"', f[8]))

with open(one("out.LRAA.*.quant.expr")) as fh:
    counts = {
        r["transcript_id"]: float(r["all_reads"])
        for r in csv.DictReader((l for l in fh if not l.startswith("#")), delimiter="\t")
    }

gene = {
    t: m for t, m in models.items()
    if m["strand"] == "+" and m["exons"] and min(m["exons"])[0] <= END and max(m["exons"])[1] >= START
}
from_start = [
    t for t, m in gene.items() if len(m["exons"]) == 1 and abs(m["exons"][0][0] - START) <= 5
]
total = sum(counts.get(t, 0) for t in gene)
held = sum(counts.get(t, 0) for t in from_start)
check(from_start, f"single-exon models begin at the gene's start ({len(from_start)})")
check(
    all(gene[t]["attrs"].get("TSS") == "True" for t in from_start), "their start is a called TSS"
)
# not to the annotated 3' end: most of these genes' reads are primed inside them
check(total > 0 and held >= MIN_SHARE * total, f"they hold the gene's reads ({held:.0f} of {total:.0f})")
check(total >= MIN_READS, f"the gene's reads are counted ({total:.0f})")

dropped = [
    int(x) for x in re.findall(r"dropped (\d+) reads whose only rare", "".join(
        open(p, errors="replace").read()
        for p in glob.glob(f"{run}/run.log") + glob.glob(f"{run}/out.chunked_work/**/*.log", recursive=True)
    ))
]
if not case.startswith(("neat1", "k562")):  # not deep enough, or not looked at
    check(sum(dropped) >= 300, f"reads of junk junctions left out of the thinned bam ({sum(dropped)})")
sys.exit(1 if fails else 0)
