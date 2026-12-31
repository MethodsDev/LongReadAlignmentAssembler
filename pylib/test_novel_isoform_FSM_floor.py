#!/usr/bin/env python3

"""min_FSM_reads_novel_isoform: a novel spliced isoform needs reads carrying its whole intron chain.

Fixture: a dominant isoform (exons 0,1,2) with many reads, and a minor isoform (exons 0,1,3)
with N full-splice-match reads plus reads over exons 1,3 only, which are unique to it but
cover just its last intron. The floor counts only the former.
"""

import os
import sys
import tempfile
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT / "pylib") not in sys.path:
    sys.path.insert(0, str(REPO_ROOT / "pylib"))

import LRAA_Globals
from GenomeFeature import Exon, Intron
from MultiPath import MultiPath
from Splice_graph import Splice_graph

CONTIG = "chr1"
EXONS = [(100, 150), (200, 250), (400, 450), (600, 650)]


@pytest.fixture(autouse=True)
def _isolate():
    keys = (
        "min_frac_gene_unique_reads",
        "min_FSM_reads_gate",
        "min_FSM_reads_retain_isoform",
        "min_unique_reads_novel_isoform",
        "min_FSM_reads_novel_isoform",
        "aggressively_assign_reads",
        "show_progress_quant_assign",
        "fraction_read_align_overlap",
    )
    saved = {k: LRAA_Globals.config[k] for k in keys}
    LRAA_Globals.config["min_frac_gene_unique_reads"] = 0.0
    LRAA_Globals.config["min_FSM_reads_gate"] = 0
    LRAA_Globals.config["min_FSM_reads_retain_isoform"] = 0
    LRAA_Globals.config["min_unique_reads_novel_isoform"] = 0
    LRAA_Globals.config["min_FSM_reads_novel_isoform"] = 2
    LRAA_Globals.config["aggressively_assign_reads"] = False
    LRAA_Globals.config["show_progress_quant_assign"] = False
    LRAA_Globals.config["fraction_read_align_overlap"] = 0.4
    LRAA_Globals.reset_read_weight_registry()
    try:
        yield
    finally:
        LRAA_Globals.config.update(saved)
        LRAA_Globals.reset_read_weight_registry()


def _fixture(n_minor_FSM, minor_is_novel=True, n_dominant=50, n_partial=5):
    Exon.reset_counter()
    sg = Splice_graph()
    exons = [Exon(CONTIG, lend, rend, "+", 1) for lend, rend in EXONS]
    for e in exons:
        sg._node_id_to_node[e.get_id()] = e
    sg._contig_acc = CONTIG
    sg._contig_strand = "+"
    ids = [e.get_id() for e in exons]
    introns = {}
    for a, b in ((0, 1), (1, 2), (1, 3)):
        intron = Intron(CONTIG, EXONS[a][1] + 1, EXONS[b][0] - 1, "+", 1)
        sg._node_id_to_node[intron.get_id()] = intron
        introns[(a, b)] = intron.get_id()

    def path(idxs):
        nodes = [ids[idxs[0]]]
        for a, b in zip(idxs, idxs[1:]):
            nodes += [introns[(a, b)], ids[b]]
        return nodes

    def transcript(idxs, tid, novel):
        t = MultiPath(sg, [path(idxs)]).toTranscript()
        t.set_gene_id("g1")
        t.set_transcript_id(tid)
        t.set_has_novel_splice_pattern(novel)
        return t

    def mp(idxs, n, prefix):
        # reads with one path are one multipath, as LRAA builds them
        return MultiPath(
            sg,
            [path(idxs)],
            read_types={"PacBio"},
            read_names={f"{prefix}{i}" for i in range(n)},
            read_count=n,
        )

    dominant = transcript([0, 1, 2], "t_dominant", True)
    minor = transcript([0, 1, 3], "t_minor", minor_is_novel)
    dominant.add_multipaths_evidence_assigned([mp([0, 1, 2], n_dominant, "d")])
    minor.add_multipaths_evidence_assigned(
        [mp([0, 1, 3], n_minor_FSM, "fsm"), mp([1, 3], n_partial, "part")]
    )
    return [dominant, minor]


def _verdicts(transcripts):
    import importlib

    with tempfile.TemporaryDirectory() as td:
        os.environ["LRAA_FILTER_DECISION_LOG"] = os.path.join(td, "f")
        try:
            import TranscriptFiltering

            importlib.reload(TranscriptFiltering)
            kept = TranscriptFiltering.filter_isoforms_by_min_isoform_fraction(
                transcripts, min_isoform_fraction=0.0, run_EM=False, max_EM_iterations=1
            )
            verdicts = {}
            for name in os.listdir(td):
                if not name.endswith(".tsv") or "prefilter" in name:
                    continue
                with open(os.path.join(td, name)) as fh:
                    hdr = fh.readline().rstrip("\n").split("\t")
                    for line in fh:
                        f = dict(zip(hdr, line.rstrip("\n").split("\t")))
                        verdicts.setdefault(f["transcript_id"], []).append(f["verdict"])
        finally:
            os.environ.pop("LRAA_FILTER_DECISION_LOG", None)
            importlib.reload(TranscriptFiltering)
        return {t.get_transcript_id() for t in kept}, verdicts


def test_novel_isoform_with_one_FSM_read_is_filtered():
    kept, verdicts = _verdicts(_fixture(n_minor_FSM=1))
    assert kept == {"t_dominant"}
    assert "filtered_novel_too_few_FSM_reads" in verdicts["t_minor"]


def test_novel_isoform_with_two_FSM_reads_is_kept():
    kept, _ = _verdicts(_fixture(n_minor_FSM=2))
    assert kept == {"t_dominant", "t_minor"}


def test_reference_chain_is_not_subject_to_the_floor():
    kept, _ = _verdicts(_fixture(n_minor_FSM=1, minor_is_novel=False))
    assert "t_minor" in kept


def test_zero_disables_the_floor():
    LRAA_Globals.config["min_FSM_reads_novel_isoform"] = 0
    kept, _ = _verdicts(_fixture(n_minor_FSM=1))
    assert kept == {"t_dominant", "t_minor"}


def test_isoform_holding_most_of_the_genes_reads_is_spared():
    # 40 of 60 reads fit only the minor isoform, none of them its whole intron chain
    kept, _ = _verdicts(_fixture(n_minor_FSM=0, n_dominant=20, n_partial=40))
    assert "t_minor" in kept


def test_under_half_of_the_genes_reads_is_not_enough():
    kept, _ = _verdicts(_fixture(n_minor_FSM=0, n_dominant=50, n_partial=40))
    assert kept == {"t_dominant"}


def test_too_few_reads_are_not_spared():
    kept, _ = _verdicts(_fixture(n_minor_FSM=0, n_dominant=4, n_partial=8))
    assert kept == {"t_dominant"}


def test_zero_disables_the_exception(monkeypatch):
    monkeypatch.setitem(LRAA_Globals.config, "min_frac_gene_reads_spare_novel_isoform", 0)
    kept, _ = _verdicts(_fixture(n_minor_FSM=0, n_dominant=20, n_partial=40))
    assert kept == {"t_dominant"}
