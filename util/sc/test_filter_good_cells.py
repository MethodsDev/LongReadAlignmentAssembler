"""filter_good_cells.R: the emptyDrops call is explicit (alpha, retain) and recorded.

Runs where R has DropletUtils (the lraa-sc image); skipped elsewhere.
"""

import csv
import gzip
import os
import random
import shutil
import subprocess

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
SCRIPT = os.path.join(HERE, "filter_good_cells.R")


def _has_dropletutils():
    if shutil.which("Rscript") is None:
        return False
    r = subprocess.run(
        ["Rscript", "-e", 'quit(status = !requireNamespace("DropletUtils", quietly = TRUE))'],
        capture_output=True,
    )
    return r.returncode == 0


pytestmark = pytest.mark.skipif(not _has_dropletutils(), reason="R DropletUtils unavailable")


def _write_matrix(d, n_genes=200, n_cells=60, n_empty=3000, seed=7):
    """Cells: ~400 UMIs from a cell profile; empties: 1-30 UMIs from an ambient profile."""
    rng = random.Random(seed)
    cell_p = [rng.random() ** 3 for _ in range(n_genes)]
    amb_p = [rng.random() for _ in range(n_genes)]
    cols = []
    for c in range(n_cells + n_empty):
        is_cell = c < n_cells
        n = rng.randint(250, 600) if is_cell else rng.randint(1, 30)
        counts = {}
        for g in rng.choices(range(n_genes), weights=cell_p if is_cell else amb_p, k=n):
            counts[g] = counts.get(g, 0) + 1
        cols.append(counts)
    os.makedirs(d)
    entries = [(g + 1, c + 1, v) for c, col in enumerate(cols) for g, v in sorted(col.items())]
    with gzip.open(os.path.join(d, "matrix.mtx.gz"), "wt") as fh:
        fh.write("%%MatrixMarket matrix coordinate integer general\n")
        fh.write(f"{n_genes} {len(cols)} {len(entries)}\n")
        for g, c, v in entries:
            fh.write(f"{g} {c} {v}\n")
    with gzip.open(os.path.join(d, "features.tsv.gz"), "wt") as fh:
        fh.write("".join(f"gene{g}\n" for g in range(n_genes)))
    with gzip.open(os.path.join(d, "barcodes.tsv.gz"), "wt") as fh:
        fh.write("".join(f"BC{c:05d}\n" for c in range(len(cols))))


def _run(tmp_path, name, *extra):
    inp = tmp_path / "in"
    if not inp.exists():
        _write_matrix(str(inp))
    out = tmp_path / name
    table = tmp_path / f"{name}.emptyDrops.tsv.gz"
    subprocess.run(
        ["Rscript", SCRIPT, "--matrix_dir", str(inp), "--output_dir", str(out),
         "--seed", "1", "--emptydrops_table", str(table), *extra],
        check=True, capture_output=True,
    )
    with open(out / "filtering_summary.tsv") as fh:
        summary = {r["Metric"]: r["Value"] for r in csv.DictReader(fh, delimiter="\t")}
    with gzip.open(out / "barcodes.tsv.gz", "rt") as fh:
        cells = fh.read().split()
    return summary, cells, table


def test_default_records_the_call_and_writes_the_table(tmp_path):
    summary, cells, table = _run(tmp_path, "default")
    assert summary["Alpha Requested"] == "Inf" and summary["Alpha Used"] == "Inf"
    assert summary["Retain Requested"] == "knee"
    assert float(summary["Retain Used"]) > 0
    assert summary["Lower Used"] == "100"
    assert summary["DropletUtils Version"].count(".") == 2
    assert summary["Random Seed"] == "1" and summary["FDR Threshold"] == "0.01"
    with gzip.open(table, "rt") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    assert list(rows[0]) == ["barcode", "Total", "LogProb", "PValue", "FDR", "Limited"]
    assert len(rows) == 3060
    tested = sum(r["FDR"] != "NA" for r in rows)
    limited = sum(r["Limited"] == "TRUE" for r in rows)
    assert int(summary["Barcodes Tested"]) == tested > 0
    assert int(summary["Barcodes Limited"]) == limited
    assert cells and set(cells) <= {f"BC{c:05d}" for c in range(60)} | {r["barcode"] for r in rows}
    # the call cells by the table
    assert sorted(cells) == sorted(r["barcode"] for r in rows if r["FDR"] != "NA" and float(r["FDR"]) <= 0.01)


def test_alpha_estimate_records_the_fitted_value(tmp_path):
    summary, _, _ = _run(tmp_path, "est", "--alpha", "estimate")
    assert summary["Alpha Requested"] == "estimate"
    fitted = float(summary["Alpha Used"])
    assert 0 < fitted < float("inf")


def test_alpha_number_is_used_as_given(tmp_path):
    summary, _, _ = _run(tmp_path, "a10", "--alpha", "10")
    assert summary["Alpha Requested"] == "10" and summary["Alpha Used"] == "10"


def test_retain_is_used_as_given(tmp_path):
    summary, cells, table = _run(tmp_path, "ret", "--retain", "200")
    assert summary["Retain Requested"] == "200" and float(summary["Retain Used"]) == 200
    with gzip.open(table, "rt") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    # every barcode at or above retain is a cell
    assert {r["barcode"] for r in rows if int(r["Total"]) >= 200} <= set(cells)


def test_a_bad_alpha_is_refused(tmp_path):
    with pytest.raises(subprocess.CalledProcessError):
        _run(tmp_path, "bad", "--alpha", "-1")
