#!/usr/bin/env python3

"""Which single-cell steps LRAA.wdl runs, for a given input set (single_cell mode).

Replaces test_sc_init_sparse_matrices_ungated.py, which pinned the same properties on
the former LRAA-singlecell.wdl:

  * the cell matrices are a deliverable of the LRAA run, not an intermediate of
    clustering: supplying cell clusters skips the empty-droplet filter and Seurat but
    still builds the matrices;
  * exactly one matrix source runs: the shard merge when the run is scattered by
    chromosome and sc_sparse_from_shards holds, else the library-wide build;
  * gene symbols are put on the filtered matrices exactly when the filter ran;
  * with single_cell false, no single-cell step is reached (bulk is unchanged).

The workflow's own gate expressions are evaluated by miniwdl over concrete scenarios.
Call outputs are bound as a file when that call is reached and as null when it is not,
the way the engine leaves them, so nothing here restates the workflow's logic.

Static parse and expression evaluation only: no docker, no fixtures, no execution.
"""

import pytest

WDL = pytest.importorskip("WDL", reason="miniwdl not installed")

from pathlib import Path

from WDL import Env, StdLib, Value

REPO = Path(__file__).resolve().parents[1]
WDL_DIR = REPO / "WDL"
_STDLIB = StdLib.Base("1.0")
_FILE = Value.File("/x")
_NULL = Value.Null()

SC_CALLS = (
    "sc_merge_shard_sparse",
    "sc_build_sparse_from_tracking",
    "sc_build_gene_body",
    "sc_collate_read_assignment_summary",
    "sc_filter_good_cells",
    "sc_seurat",
    "sc_split_quant_by_cluster",
    "sc_tar_cluster_exprs",
    "sc_cluster_pseudobulk",
    "sc_partition_bam_by_cluster",
    "sc_gffcompare",
    "sc_gene_symbols",
    "sc_rdna_mask_bed",
)


def _workflow():
    return WDL.load(str(WDL_DIR / "LRAA.wdl"), path=[str(WDL_DIR)]).workflow


def _idents(expr):
    names = []
    if isinstance(expr, WDL.Expr.Ident):
        names.append(str(expr.name))
    for child in getattr(expr, "children", []) or []:
        if isinstance(child, WDL.Expr.Base):
            names.extend(_idents(child))
    return names


def _elements(node, conditions=()):
    """(element, enclosing if/scatter nodes) for the whole body."""
    for child in getattr(node, "body", []) or []:
        if isinstance(child, (WDL.Tree.Conditional, WDL.Tree.Scatter)):
            yield from _elements(child, conditions + (child,))
        else:
            yield child, conditions


def _resolve(inputs):
    """Fixpoint over declarations and call reachability.

    A call inside a scatter counts as reached when the scatter's enclosing
    conditionals hold (its outputs are then an array; none of the single-cell gates
    reads them). Returns (env, reached)."""
    wf = _workflow()
    elems = list(_elements(wf))
    env = Env.Bindings()
    for k, v in inputs.items():
        env = env.bind(k, v)
    bound = set(inputs)
    reached = {}

    # inputs not given: their defaults
    for decl in wf.inputs or []:
        if decl.name not in bound and decl.expr is not None and not _idents(decl.expr):
            env = env.bind(decl.name, decl.expr.eval(env, _STDLIB))
            bound.add(decl.name)
        elif decl.name not in bound and decl.expr is None:
            env = env.bind(decl.name, _NULL)
            bound.add(decl.name)

    def cond_value(conds):
        """True/False when every enclosing condition can be evaluated, else None."""
        for node in conds:
            if isinstance(node, WDL.Tree.Scatter):
                continue
            if not all(n in bound for n in _idents(node.expr)):
                return None
            if not node.expr.eval(env, _STDLIB).value:
                return False
        return True

    progress = True
    while progress:
        progress = False
        for el, conds in elems:
            if isinstance(el, WDL.Tree.Call):
                if el.name in reached:
                    continue
                cv = cond_value(conds)
                if cv is None:
                    continue
                reached[el.name] = cv
                in_scatter = any(isinstance(c, WDL.Tree.Scatter) for c in conds)
                for out in el.effective_outputs:
                    name = f"{el.name}.{out.name.split('.')[-1]}"
                    if name in bound:
                        continue
                    if not cv:
                        val = _NULL
                    elif in_scatter:
                        val = Value.Array(WDL.Type.File(), [_FILE])
                    else:
                        val = _FILE if str(out.value).rstrip("?") == "File" else _NULL
                    env = env.bind(name, val)
                    bound.add(name)
                progress = True
            elif isinstance(el, WDL.Tree.Decl) and el.name not in bound and el.expr is not None:
                cv = cond_value(conds)
                if cv is None:
                    continue
                if cv is False:
                    env = env.bind(el.name, _NULL)
                    bound.add(el.name)
                    progress = True
                    continue
                if not all(n in bound for n in _idents(el.expr)):
                    continue
                try:
                    val = el.expr.eval(env, _STDLIB)
                except Exception:
                    continue
                env = env.bind(el.name, val)
                bound.add(el.name)
                progress = True
    return env, reached


def _sc_inputs(**over):
    base = {
        "single_cell": True,
        "quant_only": False,
        "scattering": "by_chromosome",
        "sc_sparse_from_shards": True,
        "sc_nucseq": False,
        "sc_cluster_cells": True,
        "enable_filter_good_cells": True,
        "cell_clusters_tsv": False,
        "ref_annot_gtf_source_gene_symbols": False,
        "annot_gtf": False,
        "emit_rdna_mask_bed": True,
        "filter_mismappings": True,
        "sc_emit_cluster_bams": False,
    }
    base.update(over)
    out = {}
    for k, v in base.items():
        if isinstance(v, bool) and k in ("cell_clusters_tsv", "ref_annot_gtf_source_gene_symbols", "annot_gtf"):
            out[k] = _FILE if v else _NULL
        elif isinstance(v, bool):
            out[k] = Value.Boolean(v)
        else:
            out[k] = Value.String(v)
    return out


def _run(**over):
    env, reached = _resolve(_sc_inputs(**over))
    missing = [c for c in SC_CALLS if c not in reached]
    assert not missing, f"could not decide reachability of {missing}"
    return env, {c: reached[c] for c in SC_CALLS}


def test_every_single_cell_call_is_known():
    names = {el.name for el, _ in _elements(_workflow()) if isinstance(el, WDL.Tree.Call)}
    shard_builds = {"sc_shard_sparse", "sc_shard_sparse_filtered"}
    assert {n for n in names if n.startswith("sc_") and n not in shard_builds} == set(SC_CALLS)


def test_bulk_reaches_no_single_cell_step():
    _, reached = _run(single_cell=False, ref_annot_gtf_source_gene_symbols=True)
    assert not any(reached.values()), reached
    env, all_reached = _resolve(_sc_inputs(single_cell=False))
    assert all_reached["sc_shard_sparse"] is False


def test_stock_single_cell():
    _, r = _run()
    assert r["sc_merge_shard_sparse"] and not r["sc_build_sparse_from_tracking"]
    assert r["sc_filter_good_cells"] and r["sc_seurat"]
    assert r["sc_split_quant_by_cluster"] and r["sc_cluster_pseudobulk"] and r["sc_tar_cluster_exprs"]
    assert r["sc_rdna_mask_bed"] and r["sc_collate_read_assignment_summary"]
    assert not r["sc_build_gene_body"]
    assert not r["sc_gene_symbols"] and not r["sc_gffcompare"]


def test_supplied_clusters_skip_filter_and_seurat_but_keep_matrices():
    _, r = _run(cell_clusters_tsv=True)
    assert not r["sc_filter_good_cells"] and not r["sc_seurat"]
    assert r["sc_merge_shard_sparse"]
    assert r["sc_split_quant_by_cluster"] and r["sc_cluster_pseudobulk"]


def test_cluster_bams_only_on_request_and_with_clusters():
    assert not _run()[1]["sc_partition_bam_by_cluster"]
    assert _run(sc_emit_cluster_bams=True)[1]["sc_partition_bam_by_cluster"]
    assert _run(sc_emit_cluster_bams=True, cell_clusters_tsv=True)[1]["sc_partition_bam_by_cluster"]
    assert not _run(sc_emit_cluster_bams=True, sc_cluster_cells=False)[1]["sc_partition_bam_by_cluster"]
    assert not _run(sc_emit_cluster_bams=True, single_cell=False)[1]["sc_partition_bam_by_cluster"]


def test_no_clustering_gives_matrices_only():
    _, r = _run(sc_cluster_cells=False)
    assert not r["sc_seurat"]
    assert not r["sc_split_quant_by_cluster"] and not r["sc_cluster_pseudobulk"]
    assert r["sc_merge_shard_sparse"]
    # the empty-droplet filter is not clustering; it still runs when enabled
    assert r["sc_filter_good_cells"]


@pytest.mark.parametrize("scattering,shards,source", [
    ("by_chromosome", True, "sc_merge_shard_sparse"),
    ("by_chromosome", False, "sc_build_sparse_from_tracking"),
    ("off", True, "sc_build_sparse_from_tracking"),
])
def test_exactly_one_matrix_source(scattering, shards, source):
    env, r = _run(scattering=scattering, sc_sparse_from_shards=shards)
    srcs = {k: r[k] for k in ("sc_merge_shard_sparse", "sc_build_sparse_from_tracking")}
    assert srcs[source] and sum(srcs.values()) == 1, srcs
    # the per-shard builds follow the same switch: inside the contig scatter when the
    # mismapping filter does not run, after it (on the corrected tracking) when it does
    for filt in (True, False):
        _, all_reached = _resolve(_sc_inputs(scattering=scattering, sc_sparse_from_shards=shards,
                                             filter_mismappings=filt))
        want = source == "sc_merge_shard_sparse"
        assert all_reached["sc_shard_sparse"] is (want and not filt)
        assert all_reached.get("sc_shard_sparse_filtered", False) is (want and filt)


def test_nucseq_builds_gene_body_matrices_and_turns_on_gene_body_counts():
    env, r = _run(sc_nucseq=True)
    assert r["sc_build_gene_body"]
    assert env["gene_body_counts_run"].value is True
    env, _ = _run(sc_nucseq=True, single_cell=False)
    assert env["gene_body_counts_run"].value is False


@pytest.mark.parametrize("quant_only,annot,gff", [(False, False, True), (True, True, True), (True, False, False)])
def test_gene_symbols(quant_only, annot, gff):
    _, r = _run(ref_annot_gtf_source_gene_symbols=True, quant_only=quant_only, annot_gtf=annot,
                filter_mismappings=not quant_only)
    assert r["sc_gene_symbols"]
    assert r["sc_gffcompare"] is gff


def test_gene_symbols_follow_the_filter_having_run():
    """Filtered matrices when the filter ran, else the unfiltered ones: select_first
    over the filter's (null when it did not run) output, then the run's matrix."""
    wf = _workflow()
    call = next(el for el, _ in _elements(wf) if isinstance(el, WDL.Tree.Call) and el.name == "sc_gene_symbols")
    for inp, raw in (("gene_sparse_tar_gz", "sc_gene_tgz"),
                     ("isoform_sparse_tar_gz", "sc_isoform_tgz"),
                     ("splice_pattern_sparse_tar_gz", "sc_splice_tgz")):
        expr = str(call.inputs[inp])
        assert expr.startswith("select_first([sc_filter_good_cells.filtered_"), expr
        assert expr.endswith(f", {raw}])"), expr
    for clusters, filt in ((False, True), (True, False)):
        _, r = _run(cell_clusters_tsv=clusters, ref_annot_gtf_source_gene_symbols=True)
        assert r["sc_filter_good_cells"] is filt


def test_split_skips_the_isoforms_the_mismapping_filter_removed():
    wf = _workflow()
    call = next(el for el, _ in _elements(wf) if isinstance(el, WDL.Tree.Call) and el.name == "sc_split_quant_by_cluster")
    assert str(call.inputs["exclude_transcripts"]) == "alignment_mismapping_filter.filterLog"
    assert str(call.inputs["quant_tracking"]) == "final_quant_tracking"
    assert str(call.inputs["quant_expr"]) == "final_quant_expr"
