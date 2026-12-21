#!/usr/bin/env python3

"""The generic multi-sample GTF merge (LRAA-merge_gtfs_from_sample_set.wdl).

Its task runs merge_LRAA_GTFs.py over the sample GTFs only: there is no pooled input
any more (that was cluster-guided single-cell discovery, removed after v0.54.0), and the
single-cell workflow no longer merges anything.
"""

from pathlib import Path

import WDL

WDL_DIR = Path(__file__).resolve().parents[1] / "WDL"
MERGE_WDL = WDL_DIR / "LRAA-merge_gtfs_from_sample_set.wdl"


def _call(workflow, name):
    def walk(nodes):
        for node in nodes:
            if isinstance(node, WDL.Tree.Call) and node.name == name:
                return node
            found = walk(getattr(node, "body", []))
            if found is not None:
                return found
        return None

    return walk(workflow.body)


def _merge_task():
    doc = WDL.load(str(MERGE_WDL))
    return next(t for t in doc.tasks if t.name == "lraa_merge_gtf_task")


def test_merge_task_has_no_pooled_input():
    task = _merge_task()
    assert "pooled_gtf" not in {d.name for d in task.inputs}
    assert "--pooled_gtf" not in str(task.command)


def test_merge_wdl_imports_nothing_single_cell():
    doc = WDL.load(str(MERGE_WDL))
    assert [imp.uri for imp in doc.imports] == []


def test_singlecell_merges_nothing():
    for rel in ("LRAA.wdl", "LRAA-singlecell.wdl"):
        doc = WDL.load(str(WDL_DIR / rel))
        assert _call(doc.workflow, "lraa_merge_gtf_task") is None, rel
        assert _call(doc.workflow, "integrate_sites") is None, rel


# ---- merge config (v0.50.0): the merge task takes --config_update ---------------------


def render_merge_task_command(inputs):
    """The lraa_merge_gtf_task command text for these task inputs, as miniwdl would run it."""
    task = _merge_task()
    env = WDL.values_from_json(inputs, task.available_inputs, task.required_inputs)
    stdlib = WDL.StdLib.Base(wdl_version="1.0")
    for decl in (task.inputs or []) + (task.postinputs or []):
        if not env.has_binding(decl.name):
            value = decl.expr.eval(env, stdlib) if decl.expr is not None else WDL.Value.Null()
            env = env.bind(decl.name, value)
    return task.command.eval(env, stdlib).value


_MERGE_INPUTS = {
    "sample_id": "S",
    "input_gtfs": ["s1.gtf", "s2.gtf"],
    "referenceGenome": "g.fa",
    "docker": "d",
    "memoryGB": 8,
}


def test_merge_task_passes_config_update_only_when_set():
    unset = render_merge_task_command(_MERGE_INPUTS)
    assert "--config_update" not in unset
    assert "--gtf s1.gtf s2.gtf" in unset
    assert "--output_gtf S.LRAA.merged.gtf" in unset
    cfg = '{"allow_unflagged_LRAA_guide": true}'
    command = render_merge_task_command(dict(_MERGE_INPUTS, config_update_json=cfg))
    assert '--config_update "$config_update_file"' in command
    # the JSON reaches the file the flag names, verbatim, through a quoted heredoc
    assert "<<'LRAA_CONFIG_UPDATE_EOF'\n" + cfg + "\nLRAA_CONFIG_UPDATE_EOF" in command


def test_merge_config_is_plumbed_from_the_workflow():
    sample_set = WDL.load(str(MERGE_WDL))
    call = _call(sample_set.workflow, "lraa_merge_gtf_task")
    assert str(call.inputs["config_update_json"]) == "config_update_json"
    assert str(call.inputs["input_gtfs"]) == "sample_gtfs"
