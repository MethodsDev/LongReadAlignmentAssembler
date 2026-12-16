"""pytest: the single-cell differential usage scripts' input handling and site-to-isoform step.

- cell_clusters.py: header lines, string cluster labels, and the errors that replace silently
  dropped cells;
- select_showcase_events.py: a site kind (or both) with no candidate events;
- feature_counts_from_sparse_matrix.py: the splice-pattern gtf with SYMBOL^hash or bare hash ids;
- site_events_to_isoforms.py: splicing classes from isoforms, and the event tie-back.
"""

import csv
import gzip
import io
import os
import subprocess
import sys
import tarfile

import pandas as pd
import pytest

HERE = os.path.dirname(os.path.realpath(__file__))
sys.path.insert(0, HERE)

import cell_clusters as cc  # noqa: E402
import site_events_to_isoforms as sei  # noqa: E402
from feature_counts_from_sparse_matrix import parse_sp_gtf, sp_gtf_lookup  # noqa: E402
from site_counts_from_lraa_support import parse_cell_clusters  # noqa: E402


def _write(path, text):
    path.write_text(text)
    return str(path)


## ---- cluster files


def test_integer_labels_with_R_header(tmp_path):
    f = _write(tmp_path / "c.tsv", "x\nAAA\t3\nCCC\t0\nGGG\t10\n")
    bcs, cl = cc.read_cell_clusters(f)
    assert bcs == ["AAA", "CCC", "GGG"] and cl == {"AAA": "3", "CCC": "0", "GGG": "10"}
    assert sorted({"Cluster_10", "Cluster_3", "Cluster_0"}, key=cc.cluster_sort_key) == ["Cluster_0", "Cluster_3", "Cluster_10"]


def test_named_header_and_string_labels(tmp_path):
    f = _write(tmp_path / "c.tsv", "cell_barcode\tcluster\nAAA\tCD14_Mono\nCCC\tB-naive\nGGG\t2\n")
    bcs, cl = parse_cell_clusters(f)
    assert bcs == ["AAA", "CCC", "GGG"]
    assert cl == {"AAA": "Cluster_CD14_Mono", "CCC": "Cluster_B-naive", "GGG": "Cluster_2"}
    assert sorted(set(cl.values()), key=cc.cluster_sort_key) == ["Cluster_2", "Cluster_B-naive", "Cluster_CD14_Mono"]


def test_string_labels_without_header_keep_first_cell(tmp_path):
    f = _write(tmp_path / "c.tsv", "AAA\tTcell\nCCC\tBcell\n")
    assert cc.read_cell_clusters(f)[1] == {"AAA": "Tcell", "CCC": "Bcell"}


def test_old_style_header_over_integers(tmp_path):
    # any non-integer first line over integer labels was a header before; it still is
    f = _write(tmp_path / "c.tsv", "barcode_id\tgroup\nAAA\t1\nCCC\t2\n")
    assert cc.read_cell_clusters(f)[1] == {"AAA": "1", "CCC": "2"}


@pytest.mark.parametrize("text,msg", [
    ("AAA\tCD4 T\n", "not allowed"),
    ("AAA\tc.1\n", "not allowed"),
    ("x\nAAA\t1\textra\n", "expected"),
    ("AAA\t1\nAAA\t2\n", "is in clusters"),
    ("# only a comment\n", "no cell"),
])
def test_bad_cluster_files_fail_loudly(tmp_path, text, msg):
    f = _write(tmp_path / "c.tsv", text)
    with pytest.raises(SystemExit, match=msg):
        cc.read_cell_clusters(f)


def test_cluster_sort_order():
    labels = ["C10", "C2", "b", "B", "3", "12", "C0", "Cluster_7"]
    assert sorted(labels, key=cc.cluster_sort_key) == ["3", "Cluster_7", "12", "B", "C0", "C2", "C10", "b"]


def test_quant_member_cluster_and_check():
    assert cc.quant_member_cluster("x/PBMCs_pbio.12.LRAA.quant-only.quant.expr") == "12"
    assert cc.quant_member_cluster("S.CD14_Mono.LRAA.quant-only.quant.expr") == "CD14_Mono"
    cc.check_quant_clusters({"1": {}, "2": {}}, ["Cluster_1"])
    with pytest.raises(SystemExit, match="Tcell"):
        cc.check_quant_clusters({"1": {}}, ["Cluster_1", "Cluster_Tcell"])


## ---- showcase selection with no candidate events


EV_COLS = ["gene_key", "gene_symbol", "cluster_A", "cluster_B", "gained_site", "lost_site", "abs_delta",
           "gene_reads_A", "gene_reads_B", "gained_usage_B", "lost_usage_A", "switch_class", "high_confidence"]


def _showcase_inputs(tmp_path, tss_rows, polya_rows):
    P = str(tmp_path / "t.dexseq")
    for kind, rows in (("TSS", tss_rows), ("PolyA", polya_rows)):
        pd.DataFrame(rows, columns=EV_COLS).to_csv(f"{P}.{kind}.events.tsv", sep="\t", index=False)
        pd.DataFrame([{"site_id": f"{kind}:s1", "gene_key": "G|chr1|+", "cluster": "Cluster_A1", "reads": 5,
                       "gene_reads": 10, "usage": 0.5}]).to_csv(f"{P}.{kind}.cluster_usage.tsv.gz", sep="\t", index=False)
    pd.DataFrame(columns=["kind", "gene_key", "gene_symbol", "gained_site", "lost_site", "splicing_class"]).to_csv(
        tmp_path / "split.tsv", sep="\t", index=False)
    _write(tmp_path / "cl.tsv", "".join(f"BC{i}\t{'A1' if i % 2 else 'B2'}\n" for i in range(20)))
    _write(tmp_path / "sites.tsv", "site_id\ttranscript_ids\nTSS:s1\tt1\n")
    _write(tmp_path / "m.gtf", 'chr1\tLRAA\texon\t1\t100\t.\t+\t.\ttranscript_id "G^t1";\n')
    q = "gene_id\ttranscript_id\tuniq_reads\tall_reads\tuniq_FSM_reads\nG\tt1\t1\t1\t1\n".encode()
    with tarfile.open(tmp_path / "q.tar.gz", "w:gz") as tf:
        for c in ("A1", "B2"):
            ti = tarfile.TarInfo(f"q/S.{c}.LRAA.quant-only.quant.expr")
            ti.size = len(q)
            tf.addfile(ti, io.BytesIO(q))
    return P


def _run_showcase(tmp_path, P):
    out = tmp_path / "events.tsv"
    r = subprocess.run([sys.executable, os.path.join(HERE, "select_showcase_events.py"), "--dexseq_prefix", P,
                        "--splicing", str(tmp_path / "split.tsv"), "--cell_clusters", str(tmp_path / "cl.tsv"),
                        "--sites", str(tmp_path / "sites.tsv"), "--gtf", str(tmp_path / "m.gtf"),
                        "--cluster_quant_tar", str(tmp_path / "q.tar.gz"), "--output", str(out)],
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    return out


def test_showcase_with_no_events_writes_header_only(tmp_path):
    out = _run_showcase(tmp_path, _showcase_inputs(tmp_path, [], []))
    lines = out.read_text().splitlines()
    assert len(lines) == 1 and lines[0].startswith("tag\tgene_symbol\tkind")


def test_showcase_when_size_filters_leave_no_events(tmp_path):
    # one high-confidence event, but its clusters have 10 cells (< --min_cluster_cells 200)
    row = ["G|chr1|+", "G", "Cluster_A1", "Cluster_B2", "TSS:s1", "TSS:s2", 0.5, 100, 100, 0.8, 0.8, "reciprocal", True]
    out = _run_showcase(tmp_path, _showcase_inputs(tmp_path, [row], []))
    assert len(out.read_text().splitlines()) == 1


## ---- splice-pattern gtf ids


def test_sp_gtf_symbol_or_bare_hash_ids(tmp_path):
    attrs = 'TSS_sites "100,150"; TSS_site_support "3,9"; PolyA "True";'
    line = 'chr1\tLRAA\ttranscript\t100\t900\t.\t+\t.\ttranscript_id "{}"; {}\n'
    sym = parse_sp_gtf(_write(tmp_path / "s.gtf", line.format("GENE1^abc123", attrs)))
    bare = parse_sp_gtf(_write(tmp_path / "b.gtf", line.format("abc123", attrs)))
    assert sym["GENE1^abc123"] == ("chr1", "+", 150, 900)
    assert sp_gtf_lookup(bare, "GENE1^abc123") == sp_gtf_lookup(sym, "GENE1^abc123") == ("chr1", "+", 150, 900)
    assert sp_gtf_lookup(sym, "GENE1^zzz") is None


## ---- site events -> isoforms


def test_relation():
    a = ((100, 200), (300, 400))
    assert sei.relation(a, a, "+", "TSS") == "alt_terminal_usage"
    assert sei.relation((), (), "+", "PolyA") == "alt_terminal_usage"
    assert sei.relation(a, (), "+", "PolyA") == "alt_splicing:terminal_exon"
    # PolyA on +: the 3' (right) end varies; the shared left part decides
    assert sei.relation(a, ((100, 200), (300, 450)), "+", "PolyA") == "alt_splicing:terminal_exon"
    assert sei.relation(a, ((100, 250), (300, 400)), "+", "PolyA") == "alt_splicing:internal"
    # TSS on +: the 5' (left) end varies
    assert sei.relation(a, ((50, 200), (300, 400)), "+", "TSS") == "alt_splicing:terminal_exon"
    assert sei.relation(a, ((50, 200), (300, 400)), "-", "TSS") == "alt_splicing:internal"
    # an extra intron at the varying end (intronic PolyA / alternative last exon)
    assert sei.relation(((100, 200),), a, "+", "PolyA") == "alt_splicing:terminal_exon"


def test_site_events_to_isoforms(tmp_path):
    _write(tmp_path / "sites.tsv",
           "site_id\tstrand\ttranscript_ids\n"
           "PolyA:p1\t+\tt1,t2,o1\nPolyA:p2\t+\tt3\nPolyA:p3\t+\tt1\nTSS:a\t+\tt1\nTSS:b\t+\tt3\n")
    gtf = "".join(f'chr1\tLRAA\ttranscript\t1\t9\t.\t+\t.\ttranscript_id "{s}^{t}";\n'
                  for s, t in (("G", "t1"), ("G", "t2"), ("G", "t3"), ("OTHER", "o1")))
    _write(tmp_path / "m.gtf", gtf)
    _write(tmp_path / "q.expr",
           "# LRAA\ntranscript_id\tall_reads\tintrons\n"
           "t1\t10\tchr1:(+)[(100, 200), (300, 400)]\n"
           "t2\t50\tchr1:(+)[(100, 200), (300, 400)]\n"
           "o1\t99\tchr1:(+)[(100, 200)]\n"
           "t3\t5\tchr1:(+)[(100, 200), (300, 450)]\n")
    rows = [("PolyA", "G|chr1|+", "G", "PolyA:p1", "PolyA:p2", "unresolved"),
            ("PolyA", "G|chr1|+", "G", "PolyA:p3", "PolyA:p1", "unspliced_site"),
            ("TSS", "G|chr1|+", "G", "TSS:a", "TSS:b", "alt_terminal_usage")]
    with open(tmp_path / "split.tsv", "w") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["kind", "gene_key", "gene_symbol", "gained_site", "lost_site", "splicing_class"])
        w.writerows(rows)
    ev = pd.DataFrame([{"gene_key": "G|chr1|+", "gene_symbol": "G", "cluster_A": "Cluster_1", "cluster_B": "Cluster_2",
                        "gained_site": "PolyA:p2", "lost_site": "PolyA:p1", "abs_delta": 0.4}])  # reversed orientation
    ev.to_csv(tmp_path / "ev.tsv", sep="\t", index=False)
    r = subprocess.run([sys.executable, os.path.join(HERE, "site_events_to_isoforms.py"),
                        "--splicing", str(tmp_path / "split.tsv"), "--sites", str(tmp_path / "sites.tsv"),
                        "--quant", str(tmp_path / "q.expr"), "--gtf", str(tmp_path / "m.gtf"),
                        "--output", str(tmp_path / "final.tsv"), "--events", f"PolyA={tmp_path / 'ev.tsv'}",
                        "--events_output_prefix", str(tmp_path / "out")], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    f = pd.read_csv(tmp_path / "final.tsv", sep="\t", keep_default_na=False)
    # p1: the gene's own most expressed carrier is t2 (o1 is another gene's, though more expressed)
    # p3 vs p1: t1 and t2 share their intron chain -> tandem
    assert list(f.splicing_class) == ["alt_splicing:terminal_exon", "alt_terminal_usage", "alt_terminal_usage"]
    assert list(f.reads_class) == ["unresolved", "unspliced_site", "alt_terminal_usage"]
    assert list(f.class_source) == ["isoforms", "isoforms", "reads"]
    assert list(f.gained_isoform) == ["t2", "t1", ""] and list(f.lost_isoform) == ["t3", "t2", ""]
    e = pd.read_csv(tmp_path / "out.PolyA.events.isoforms.tsv", sep="\t", keep_default_na=False)
    assert list(e.columns[:7]) == ["gene_key", "gene_symbol", "cluster_A", "cluster_B", "gained_site", "lost_site",
                                   "splicing_class"]
    assert e.splicing_class[0] == "alt_splicing:terminal_exon"
    assert e.gained_transcript_ids[0] == "t3" and e.lost_transcript_ids[0] == "t1,t2"
    assert e.gained_isoform[0] == "t3" and e.lost_isoform[0] == "t2"
    assert e.lost_isoform_introns[0] == "chr1:(+)[(100, 200), (300, 400)]"
