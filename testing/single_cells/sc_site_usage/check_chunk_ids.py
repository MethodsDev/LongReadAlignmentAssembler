#!/usr/bin/env python3
"""Model ids of a chunked run carry their chunk's name (chr6_03_plus@t:chr6:+:comp-64:iso-35), and the same
t:... id can occur in several chunks, so the read-track tools must use the id whole.

  --relabel    write this test's inputs with a chunk name put before every model id, plus a second chunk's rows:
               reads of other models under the same t:... ids, which must not be counted
  --compare    check that the read tracks and read counts made from them equal the test's own, once the chunk
               name is taken off
"""
import argparse
import gzip
import io
import os
import re
import sys
import tarfile

CHUNK, OTHER = "chunk_03@", "chunk_07@"
ID = re.compile(r"(?<![\w@:])t:chr")


def relabel(text, chunk=CHUNK):
    return ID.sub(chunk + "t:chr", text)


def write_inputs(data, sites, events, outdir):
    os.makedirs(outdir, exist_ok=True)
    for src, name in ((f"{data}/models.gtf", "models.gtf"), (sites, "sites.tsv"), (events, "events.tsv")):
        with open(src) as fh, open(f"{outdir}/{name}", "w") as ofh:
            ofh.write(relabel(fh.read()))
    with gzip.open(f"{data}/tracking.tsv.gz", "rt") as fh, gzip.open(f"{outdir}/tracking.tsv.gz", "wt") as ofh:
        for line in fh:
            ofh.write(relabel(line))
            if "\tt:chr" in line:
                f = relabel(line, OTHER).split("\t")
                f[5] += "other"
                ofh.write("\t".join(f))
    with tarfile.open(f"{data}/cluster_quant.tar.gz") as src, tarfile.open(f"{outdir}/cluster_quant.tar.gz", "w:gz") as dst:
        for mem in src.getmembers():
            if not mem.isfile():
                continue
            out = relabel(src.extractfile(mem).read().decode()).encode()
            info = tarfile.TarInfo(mem.name)
            info.size = len(out)
            dst.addfile(info, io.BytesIO(out))


def compare(ours, chunked):
    failures = 0
    names = ["manifest.tsv"] + sorted(f for f in os.listdir(ours) if f.endswith((".reads.tsv", ".ends.tsv", ".totals.tsv")))
    for name in names:
        a = open(f"{ours}/{name}").read()
        b = open(f"{chunked}/{name}").read() if os.path.exists(f"{chunked}/{name}") else ""
        b = "".join(l for l in b.splitlines(keepends=True) if not (name == "counts.totals.tsv" and OTHER in l))
        named = CHUNK in b or not ID.search(a)
        ok = len(a.splitlines()) > 1 and named and OTHER not in b and b.replace(CHUNK, "") == a
        failures += not ok
        print(f"{'ok   ' if ok else 'FAIL '} {name}: {len(a.splitlines()) - 1} rows, the same from ids with chunk names")
    print(f"\n{failures} check(s) failed" if failures else "\nall checks passed")
    return 1 if failures else 0


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--relabel", action="store_true")
    p.add_argument("--data")
    p.add_argument("--sites")
    p.add_argument("--events")
    p.add_argument("--outdir")
    p.add_argument("--compare", nargs=2, metavar=("OURS", "CHUNKED"))
    a = p.parse_args()
    if a.relabel:
        write_inputs(a.data, a.sites, a.events, a.outdir)
    else:
        sys.exit(compare(*a.compare))
