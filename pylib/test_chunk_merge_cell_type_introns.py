#!/usr/bin/env python3
"""The chunk merge moves the introns named in cell_type_intron_kept, not the clusters."""

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from ChunkedRun import _shift_cell_type_introns, merge_discovery_gtf  # noqa: E402


def test_introns_shift_and_numeric_clusters_do_not():
    attrs = 'transcript_id "t:1-2:3"; cell_type_intron_kept "10-20:8,4;30-40:12"; TSS "True";'
    assert _shift_cell_type_introns(attrs, 1000) == (
        'transcript_id "t:1-2:3"; cell_type_intron_kept "1010-1020:8,4;1030-1040:12"; TSS "True";'
    )
    assert _shift_cell_type_introns(attrs, 0) == attrs


def test_merged_label_names_an_intron_of_its_model(tmp_path, monkeypatch):
    import ChunkedRun

    monkeypatch.setattr(ChunkedRun, "merged_id_plan", lambda units: {})
    monkeypatch.setattr(ChunkedRun, "merged_provenance_header", lambda units, suffix: [])
    monkeypatch.setattr(ChunkedRun, "mapped_id", lambda plan, unit, kind, value: value)
    a = 'gene_id "g"; transcript_id "t";'
    (tmp_path / "u.gtf").write_text(
        f'chr1\tL\ttranscript\t100\t400\t.\t+\t.\t{a} cell_type_intron_kept "201-299:8";\n'
        f"chr1\tL\texon\t100\t200\t.\t+\t.\t{a}\n"
        f"chr1\tL\texon\t300\t400\t.\t+\t.\t{a}\n"
    )
    units = [{"unit_id": "u", "offset": 5000, "quant_prefix": str(tmp_path / "u")}]
    out = open(merge_discovery_gtf(str(tmp_path), units)["gtf"]).read()
    assert 'cell_type_intron_kept "5201-5299:8"' in out
    assert "\t5100\t5200\t" in out and "\t5300\t5400\t" in out
