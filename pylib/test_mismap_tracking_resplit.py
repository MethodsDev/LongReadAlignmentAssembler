#!/usr/bin/env python3
# encoding: utf-8

"""Tracking correction after the alignment-mismapping filter (MismapTrackingResplit).

When the filter removes isoforms, their tracking rows go, reads they shared are re-split
over the read's surviving isoforms (keeping the read's total), reads with only removed
isoforms become unassigned, and quant.expr is recomputed from the corrected tracking.

The quant check does not use a hand-written expectation: the corrected tracking is fed
through the real streaming quant writer (StreamingQuant.StreamingTotals.record +
write_expr, then the merge's genome-wide TPM), and the recomputed quant.expr must match
it column for column.
"""

import csv
import gzip
import io
from collections import OrderedDict

import pytest

import LRAA_Globals
import StreamingQuant
import MismapTrackingResplit as MTR
import AlignmentMismappingFilter as AMF

HEADER = [
    "gene_id", "transcript_id", "transcript_splice_hash_code", "num_exons", "mp_id",
    "read_name", "frac_assigned", "read_weight", "is_unique", "is_FSM",
]

# transcript -> gene. A3 and Cbad are removed by the filter.
TX = OrderedDict([("A1", "gA"), ("A2", "gA"), ("A3", "gA"), ("B1", "gB"), ("Cbad", "gC"),
                  ("C2", "gC")])
DROP = {"A3", "Cbad"}

# (mp, read, [(tid, frac, is_fsm)]) -- one entry per read, as the writer groups them
READS = [
    # shared with a removed isoform -> A1 takes all, becomes unique (and unique-FSM)
    ("mp1", "r1", [("A1", 0.5, 1), ("A3", 0.5, 0)]),
    # three-way -> rescaled 0.25 / 0.75, still not unique
    ("mp2", "r2", [("A1", 0.2, 0), ("A2", 0.6, 1), ("A3", 0.2, 0)]),
    # only a removed isoform -> unassigned
    ("mp3", "r3", [("Cbad", 1.0, 1)]),
    # untouched
    ("mp4", "r4", [("B1", 1.0, 1)]),
    # cross-gene: removed Cbad + surviving B1 -> B1 takes all (gene gB is affected)
    ("mp5", "r5", [("B1", 0.3, 0), ("Cbad", 0.7, 0)]),
    # survivor held no mass -> equal split of the read's total over survivors
    ("mp6", "r6", [("A2", 0.0, 0), ("A3", 1.0, 0)]),
    # untouched, shared. (Values chosen so no isoform total lands on an x.x5 rounding
    # tie: summed in a different order, such a total can print either way.)
    ("mp7", "r7", [("A1", 0.45, 0), ("A2", 0.55, 0)]),
    ("mp8", "r8", [("C2", 1.0, 0)]),
]
NUM_TOTAL_READS = 1000


def _tracking_lines(reads):
    """Rows in BATCH order (grouped by isoform), so one read's rows are not adjacent."""
    rows = []
    for mp, read, assigns in reads:
        uniq = "1" if len(assigns) == 1 else "0"
        for tid, frac, fsm in assigns:
            rows.append([TX[tid], tid, tid, "1", mp, read, f"{frac:.6f}", "1.000000", uniq,
                         str(fsm)])
    order = {t: i for i, t in enumerate(TX)}
    rows.sort(key=lambda r: (order[r[1]], r[5]))
    return ["\t".join(r) + "\n" for r in rows]


def _write_tracking(path, gz, reads=READS):
    text = "# LRAA version vTEST\n" + "\t".join(HEADER) + "\n" + "".join(_tracking_lines(reads))
    if gz:
        with gzip.open(path, "wt") as fh:
            fh.write(text)
    else:
        with open(path, "wt") as fh:
            fh.write(text)


def _read_tracking(path):
    with MTR.open_text_in(path) as fh:
        lines = fh.read().splitlines()
    comments = [l for l in lines if l.startswith("#")]
    body = [l for l in lines if not l.startswith("#")]
    assert body[0].split("\t") == HEADER
    return comments, [dict(zip(HEADER, l.split("\t"))) for l in body[1:]]


class _MockTx:
    def __init__(self, tid):
        self.tid = tid

    def get_transcript_id(self):
        return self.tid

    def get_output_gene_id(self):
        return TX[self.tid]

    def get_num_exon_segments(self):
        return 1

    def get_exons_string(self):
        return "100-200"

    def get_introns_string(self):
        return ""


def _streaming_quant(tracking_path, tids):
    """quant.expr rows exactly as the streaming writer + genome-wide merge produce them."""
    _, rows = _read_tracking(tracking_path)
    by_read = OrderedDict()
    for r in rows:
        by_read.setdefault((r["mp_id"], r["read_name"]), []).append(
            (r["gene_id"], r["transcript_id"], r["transcript_splice_hash_code"],
             int(r["num_exons"]), r["mp_id"], float(r["frac_assigned"]),
             float(r["read_weight"]), int(r["is_FSM"])))
    totals = StreamingQuant.StreamingTotals()
    for read_rows in by_read.values():
        totals.record(read_rows)
    buf = io.StringIO()
    StreamingQuant.write_expr([_MockTx(t) for t in tids], totals, buf)
    fieldnames = ["gene_id", "transcript_id", "uniq_reads", "all_reads", "isoform_fraction",
                  "unique_gene_read_fraction", "TPM", "exons", "introns", "splice_hash_code",
                  "RPM_total_reads", "uniq_FSM_reads", "has_FSM_read"]
    out = [dict(zip(fieldnames, l.split("\t"))) for l in buf.getvalue().splitlines()]
    # the genome-wide merge (_merge_quant_expr_files): TPM from the printed all_reads
    total = sum(float(r["all_reads"]) for r in out)
    for r in out:
        r["TPM"] = f"{float(r['all_reads']) / total * 1e6:.3f}"
    return fieldnames, out


@pytest.fixture(autouse=True)
def _num_total_reads(monkeypatch):
    monkeypatch.setitem(LRAA_Globals.config, "num_total_reads", NUM_TOTAL_READS)


@pytest.mark.parametrize("gz", [False, True])
def test_resplit_rows_and_format(tmp_path, gz):
    tin = str(tmp_path / ("in.tracking" + (".gz" if gz else "")))
    tout = str(tmp_path / "out.tracking.tmp")
    _write_tracking(tin, gz)

    res = MTR.resplit_tracking(tin, tout, DROP)

    # same compression as the input, whatever the output's name says
    assert MTR.is_gzipped(tout) == gz
    comments, rows = _read_tracking(tout)
    assert comments == ["# LRAA version vTEST"]

    by_read = {}
    for r in rows:
        by_read.setdefault(r["read_name"], {})[r["transcript_id"]] = r
    assert not any(r["transcript_id"] in DROP for r in rows)

    # shared read: survivor rescaled to the read's old total, now unique
    assert by_read["r1"]["A1"]["frac_assigned"] == "1.000000"
    assert by_read["r1"]["A1"]["is_unique"] == "1"
    # three-way: proportional rescale, not unique
    assert by_read["r2"]["A1"]["frac_assigned"] == "0.250000"
    assert by_read["r2"]["A2"]["frac_assigned"] == "0.750000"
    assert {r["is_unique"] for r in by_read["r2"].values()} == {"0"}
    # only-removed read: unassigned
    assert "r3" not in by_read
    # cross-gene
    assert by_read["r5"]["B1"]["frac_assigned"] == "1.000000"
    assert by_read["r5"]["B1"]["is_unique"] == "1"
    # zero-mass survivor: equal split of the old total
    assert by_read["r6"]["A2"]["frac_assigned"] == "1.000000"
    # untouched reads verbatim
    assert by_read["r7"]["A1"]["frac_assigned"] == "0.450000"
    assert by_read["r4"]["B1"]["is_unique"] == "1"

    # every surviving read keeps its total
    for read, (mp, _, assigns) in {r[1]: r for r in READS}.items():
        if read == "r3":
            continue
        assert sum(float(x["frac_assigned"]) for x in by_read[read].values()) == pytest.approx(
            sum(a[1] for a in assigns))

    assert res.n_removed_isoforms == 2
    assert res.reads_affected == 5           # r1 r2 r3 r5 r6
    assert res.reads_resplit == 4
    assert res.reads_unassigned == 1
    assert res.reads_resplit_equal == 1
    assert res.rows_removed == 5             # A3 x3, Cbad x2
    assert res.rows_in == 14 and res.rows_out == 9


def test_no_affected_reads_copies_rows_verbatim(tmp_path):
    tin = str(tmp_path / "in.tracking")
    tout = str(tmp_path / "out.tracking")
    _write_tracking(tin, False)
    res = MTR.resplit_tracking(tin, tout, {"not_there"})
    assert open(tin).read() == open(tout).read()
    assert res.rows_removed == 0 and res.reads_affected == 0


@pytest.mark.parametrize("give_total", [True, False])
def test_quant_recompute_matches_streaming_writer(tmp_path, give_total):
    tin = str(tmp_path / "in.tracking.gz")
    tout = str(tmp_path / "out.tracking.gz")
    _write_tracking(tin, True)

    # the run's quant.expr, as the streaming writer made it from the uncorrected tracking
    fieldnames, before = _streaming_quant(tin, list(TX))

    res = MTR.resplit_tracking(tin, tout, DROP)
    survivors, stats = MTR.recompute_quant_rows(
        fieldnames, before, DROP, res,
        num_total_reads=NUM_TOTAL_READS if give_total else None)

    # what the streaming writer would produce from the corrected tracking
    _, expected = _streaming_quant(tout, [t for t in TX if t not in DROP])

    got = {r["transcript_id"]: r for r in survivors}
    assert set(got) == {r["transcript_id"] for r in expected}
    for e in expected:
        g = got[e["transcript_id"]]
        for col in fieldnames:
            if col == "RPM_total_reads" and not give_total:
                # back-derived constant from printed values: close, not exact
                assert float(g[col]) == pytest.approx(float(e[col]), abs=0.5), col
            else:
                assert g[col] == e[col], (e["transcript_id"], col, g[col], e[col])
    assert stats["tracking_inconsistent"] == 0
    assert stats["dropped_expressed_without_rows"] == 0
    assert stats["genes_affected"] == 3      # gA, gB (cross-gene read), gC (lost Cbad)


def test_quant_recompute_delta_when_not_streaming_derived(tmp_path):
    """--no_stream_reads with coverage normalization: all_reads is not the tracking sum.
    The correction is then applied as a delta on the printed value."""
    tin = str(tmp_path / "in.tracking")
    tout = str(tmp_path / "out.tracking")
    _write_tracking(tin, False)
    fieldnames, before = _streaming_quant(tin, list(TX))
    for r in before:
        if r["transcript_id"] == "A1":
            r["all_reads"] = "10.0"          # tracking sum is 1.1
    res = MTR.resplit_tracking(tin, tout, DROP)
    survivors, stats = MTR.recompute_quant_rows(fieldnames, before, DROP, res,
                                                num_total_reads=NUM_TOTAL_READS)
    a1 = {r["transcript_id"]: r for r in survivors}["A1"]
    # A1 gains 0.5 (r1) + 0.05 (r2)
    assert a1["all_reads"] == "10.6"   # 10.55 printed
    assert stats["tracking_inconsistent"] == 1


def test_gene_body_sidecar(tmp_path):
    tin = str(tmp_path / "in.tracking.gz")
    tout = str(tmp_path / "out.tracking.gz")
    _write_tracking(tin, True)
    res = MTR.resplit_tracking(tin, tout, DROP)

    gb_header = ["gene_id", "read_name", "frac_assigned", "splice_class", "source",
                 "n_genes", "aligned_bp", "exonic_bp", "intronic_bp"]
    gb_in = str(tmp_path / "in.gene_body.tracking.gz")
    lines = ["# LRAA version vTEST", "\t".join(gb_header),
             "gA\tr1\t1.000000\tS\tisoform\t1\t100\t100\t0",
             "gC\tr3\t1.000000\tS\tisoform\t1\t100\t100\t0",
             "#strand_check\tchrX+\t10\t0",
             "gB\tr5\t0.300000\tA\tisoform\t2\t100\t100\t0",
             "gC\tr5\t0.700000\tA\tisoform\t2\t100\t100\t0",
             "gA\tr9\t1.000000\tU\tgene_body:no_path\t1\t100\t50\t50"]
    with gzip.open(gb_in, "wt") as fh:
        fh.write("\n".join(lines) + "\n")
    gb_out = str(tmp_path / "out.gene_body.tmp")
    stats = MTR.correct_gene_body_tracking(gb_in, gb_out, res)
    assert MTR.is_gzipped(gb_out)
    with gzip.open(gb_out, "rt") as fh:
        out = fh.read().splitlines()
    assert out == ["# LRAA version vTEST", "\t".join(gb_header),
                   "gA\tr1\t1.000000\tS\tisoform\t1\t100\t100\t0",   # same gene, same total
                   "#strand_check\tchrX+\t10\t0",                     # passes through
                   "gB\tr5\t1.000000\tA\tisoform\t1\t100\t100\t0",   # gains gC's share
                   "gA\tr9\t1.000000\tU\tgene_body:no_path\t1\t100\t50\t50"]
    assert stats["rows_removed"] == 2                                 # r3 (unassigned), r5/gC


def _write_quant(path, fieldnames, rows):
    with open(path, "wt", newline="") as fh:
        fh.write("# LRAA version vTEST\n")
        w = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t", lineterminator="\n")
        w.writeheader()
        for r in rows:
            w.writerow(r)


def test_run_mismapping_filter_end_to_end(tmp_path, monkeypatch):
    """The filter entry point corrects tracking + quant together and logs the counts."""
    tin = str(tmp_path / "in.tracking.gz")
    _write_tracking(tin, True)
    fieldnames, before = _streaming_quant(tin, list(TX))
    quant = str(tmp_path / "in.quant.expr")
    _write_quant(quant, fieldnames, before)
    gtf = str(tmp_path / "in.gtf")
    with open(gtf, "wt") as fh:
        for i, (tid, gid) in enumerate(TX.items()):
            for feat in ("transcript", "exon"):
                fh.write(f'chr1\tLRAA\t{feat}\t{100 + i}\t{400 + i}\t.\t+\t.\t'
                         f'gene_id "{gid}"; transcript_id "{tid}";\n')

    monkeypatch.setattr(AMF, "_detect_mirror",
                        lambda *a, **k: {"A3": ("A1", 0.9, 0.001), "Cbad": ("B1", 0.9, 0.001)})
    monkeypatch.setattr(AMF, "_detect_sequence", lambda *a, **k: {})
    out_q = str(tmp_path / "out.quant.expr")
    out_t = str(tmp_path / "out.tracking.tmp")
    log = str(tmp_path / "filter.log")
    drop = AMF.run_mismapping_filter(
        gtf_in=gtf, quant_in=quant, genome_fasta="/x", gtf_out=str(tmp_path / "out.gtf"),
        quant_out=out_q, log_out=log, workdir=str(tmp_path),
        tracking_in=tin, tracking_out=out_t, num_total_reads=NUM_TOTAL_READS)
    assert drop == DROP

    _, expected = _streaming_quant(out_t, [t for t in TX if t not in DROP])
    with open(out_q) as fh:
        assert fh.readline().startswith("# LRAA version")
        got = list(csv.DictReader(fh, delimiter="\t"))
    assert [(r["transcript_id"], r["all_reads"], r["uniq_reads"], r["isoform_fraction"],
             r["TPM"]) for r in sorted(got, key=lambda r: r["transcript_id"])] == \
        [(r["transcript_id"], r["all_reads"], r["uniq_reads"], r["isoform_fraction"],
          r["TPM"]) for r in sorted(expected, key=lambda r: r["transcript_id"])]

    first = open(log).readline()
    assert "2 of 6 models removed" in first
    assert "5 rows removed" in first and "4 reads re-split" in first
    assert "1 reads made unassigned" in first
    assert MTR.read_drop_set_from_filter_log(log) == DROP


def test_resplit_can_be_turned_off(tmp_path, monkeypatch):
    tin = str(tmp_path / "in.tracking.gz")
    _write_tracking(tin, True)
    fieldnames, before = _streaming_quant(tin, list(TX))
    quant = str(tmp_path / "in.quant.expr")
    _write_quant(quant, fieldnames, before)
    gtf = str(tmp_path / "in.gtf")
    with open(gtf, "wt") as fh:
        for tid, gid in TX.items():
            fh.write(f'chr1\tLRAA\texon\t100\t400\t.\t+\t.\tgene_id "{gid}"; transcript_id "{tid}";\n')
    monkeypatch.setattr(AMF, "_detect_mirror", lambda *a, **k: {"A3": ("A1", 0.9, 0.001)})
    monkeypatch.setattr(AMF, "_detect_sequence", lambda *a, **k: {})
    monkeypatch.setitem(LRAA_Globals.config, "mismap_resplit_tracking", False)
    out_t = str(tmp_path / "out.tracking.tmp")
    AMF.run_mismapping_filter(
        gtf_in=gtf, quant_in=quant, genome_fasta="/x", gtf_out=str(tmp_path / "o.gtf"),
        quant_out=str(tmp_path / "o.qe"), log_out=str(tmp_path / "log"),
        workdir=str(tmp_path), tracking_in=tin, tracking_out=out_t)
    import os
    assert not os.path.exists(out_t)


# ---- per-shard correction (sc shard matrices) == merged correction --------------------


def test_per_shard_correction_equals_merged(tmp_path):
    """The sc shard matrices are built from each shard's tracking corrected on its own.
    A read's rows all lie in one shard, so the shards' corrected rows together must be
    exactly the merged tracking's corrected rows."""
    shard_reads = [READS[0::2], READS[1::2]]
    merged_in = str(tmp_path / "merged.tracking.gz")
    _write_tracking(merged_in, True)
    MTR.resplit_tracking(merged_in, str(tmp_path / "merged.out.gz"), DROP)
    _, merged_rows = _read_tracking(str(tmp_path / "merged.out.gz"))

    shard_rows = []
    for i, reads in enumerate(shard_reads):
        sin = str(tmp_path / f"shard{i}.tracking.gz")
        _write_tracking(sin, True, reads=reads)
        MTR.resplit_tracking(sin, str(tmp_path / f"shard{i}.out.gz"), DROP)
        shard_rows += _read_tracking(str(tmp_path / f"shard{i}.out.gz"))[1]

    key = lambda r: tuple(r[c] for c in HEADER)
    assert sorted(map(key, shard_rows)) == sorted(map(key, merged_rows))


def test_apply_to_tracking_cli(tmp_path):
    import os, subprocess, sys
    script = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "util",
                          "apply_mismapping_filter_to_tracking.py")
    log = str(tmp_path / "filter.log")
    with open(log, "wt") as fh:
        fh.write("# LRAA alignment-mismapping filter: 2 of 6 models removed, 4 retained\n"
                 "transcript_id\tgene_id\tdetector\n"
                 "A3\tgA\tmirror\nCbad\tgC\tmirror\n")
    for gz in (False, True):
        tin = str(tmp_path / ("cli.tracking" + (".gz" if gz else "")))
        tout = str(tmp_path / ("cli.out" + (".gz" if gz else "")))
        _write_tracking(tin, gz)
        subprocess.check_call([sys.executable, script, "--filter_log", log,
                               "--tracking", tin, "--output", tout])
        assert MTR.is_gzipped(tout) == gz
        _, rows = _read_tracking(tout)
        assert not any(r["transcript_id"] in DROP for r in rows)
        assert len(rows) == 9


# ---- WDL wiring ------------------------------------------------------------------------


def _wdl_call(workflow, name):
    import WDL

    def walk(nodes):
        for node in nodes:
            if isinstance(node, WDL.Tree.Call) and node.name == name:
                return node
            found = walk(getattr(node, "body", []))
            if found is not None:
                return found
        return None

    return walk(workflow.body)


def test_wdl_filter_task_corrects_tracking_and_feeds_outputs():
    import os
    import WDL

    wdl = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "WDL", "LRAA.wdl")
    doc = WDL.load(wdl)
    call = _wdl_call(doc.workflow, "alignment_mismapping_filter")
    assert "mergeQuantResults.mergedQuantTrackingFile" in str(call.inputs["lraaQuantTracking"])
    assert str(call.inputs["lraaGeneBodyTracking"]) == "gene_body_tracking_merged"

    outputs = {o.name: str(o.expr) for o in doc.workflow.outputs}
    # outputs may name a body declaration (final_*) that the single-cell block shares
    decls = {}

    def collect(nodes):
        for node in nodes:
            if isinstance(node, WDL.Tree.Decl) and node.expr is not None:
                decls[node.name] = str(node.expr)
            collect(getattr(node, "body", []))

    collect(doc.workflow.body)
    outputs = {k: decls.get(v, v) for k, v in outputs.items()}
    assert outputs["mergedQuantTracking"].startswith(
        "select_first([alignment_mismapping_filter.filteredQuantTracking")
    assert "alignment_mismapping_filter.filteredGeneBodyTracking" in outputs["mergedGeneBodyTracking"]
    assert "sc_shard_sparse_filtered.shard_sparse_tar" in outputs["scShardSparse"]

    # shard matrices after the filter get its log; the in-scatter build only runs when
    # the filter does not
    post = _wdl_call(doc.workflow, "sc_shard_sparse_filtered")
    assert str(post.inputs["mismapping_filter_log"]) == "alignment_mismapping_filter.filterLog"

    task = next(t for t in doc.tasks if t.name == "alignment_mismapping_filter")
    assert "--quant_tracking" in str(task.command)
    assert {o.name for o in task.outputs} >= {"filteredQuantTracking", "filteredGeneBodyTracking"}


def test_genes_fully_removed():
    assert MTR.genes_fully_removed(TX, DROP) == set()          # gA, gC keep a model
    assert MTR.genes_fully_removed(TX, DROP | {"C2"}) == {"gC"}


def test_gene_body_rows_of_a_fully_removed_gene_go(tmp_path):
    """User rule (2026-12-21): a gene whose every isoform the filter removed loses its
    gene-body rows of every source, so it is in no gene_full / sc gene matrix. A read it
    shared with another gene keeps its total there."""
    drop = DROP | {"C2"}                                       # gC has no model left
    tin = str(tmp_path / "in.tracking.gz")
    _write_tracking(tin, True)
    res = MTR.resplit_tracking(tin, str(tmp_path / "out.tracking.gz"), drop)

    gb_header = ["gene_id", "read_name", "frac_assigned", "splice_class", "source",
                 "n_genes", "aligned_bp", "exonic_bp", "intronic_bp"]
    gb_in = str(tmp_path / "in.gene_body.tracking")
    lines = ["\t".join(gb_header),
             "gC\tr20\t1.000000\tU\tgene_body:no_path\t1\t100\t0\t100",       # only gC
             "gA\tr21\t0.500000\tU\tgene_body:no_path\t2\t100\t0\t100",       # shared
             "gC\tr21\t0.500000\tU\tgene_body:no_path\t2\t100\t0\t100",
             "gB\tr22\t1.000000\tU\tgene_body:no_path\t1\t100\t0\t100"]       # untouched
    with open(gb_in, "wt") as fh:
        fh.write("\n".join(lines) + "\n")
    gb_out = str(tmp_path / "out.gene_body")
    stats = MTR.correct_gene_body_tracking(
        gb_in, gb_out, res, removed_genes=MTR.genes_fully_removed(TX, drop))
    with open(gb_out) as fh:
        out = fh.read().splitlines()
    assert not [l for l in out[1:] if l.startswith("gC\t")]
    assert "gB\tr22\t1.000000\tU\tgene_body:no_path\t1\t100\t0\t100" in out
    assert "gA\tr21\t1.000000\tU\tgene_body:no_path\t1\t100\t0\t100" in out
    assert stats["genes_removed"] == 1
    assert stats["gene_body_rows_removed"] == 2
    assert stats["gene_body_reads_unassigned"] == 1

    # without removed_genes the old behaviour stands: non-isoform rows pass through
    gb_out2 = str(tmp_path / "out2.gene_body")
    MTR.correct_gene_body_tracking(gb_in, gb_out2, res)
    with open(gb_out2) as fh:
        assert fh.read().splitlines()[1:] == lines[1:]
