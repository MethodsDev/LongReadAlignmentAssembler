#!/usr/bin/env python3
"""Print the Terra merge task's command (WDL/LRAA-merge_gtfs_from_sample_set.wdl
lraa_merge_gtf_task) for these inputs, as miniwdl renders it, so the Makefile can run it
outside a container.

usage: render_merge_task.py <genome.fa> <a.gtf> <b.gtf> [config_update_json]
"""

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../pylib"))
from test_wdl_merge_gtf_task import render_merge_task_command  # noqa: E402

genome, gtf_a, gtf_b = sys.argv[1:4]
inputs = {
    "sample_id": "S",
    "input_gtfs": [gtf_a, gtf_b],
    "referenceGenome": genome,
    "docker": "unused",
    "memoryGB": 8,
}
if len(sys.argv) > 4:
    inputs["config_update_json"] = sys.argv[4]
print(render_merge_task_command(inputs))
