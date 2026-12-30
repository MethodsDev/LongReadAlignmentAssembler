#!/usr/bin/env python3
"""What vouches for a single-exon model's 3' end: a PolyA site or a PAS hexamer."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import LRAA_Globals
import TranscriptFiltering
from Transcript import Transcript


def _model(polyA=False, pas=None, exons=((1000, 2000),)):
    t = Transcript("chr1", [list(e) for e in exons], "+")
    t.set_boundary_annotations((False, polyA, None, 5 if polyA else None))
    t.set_polyA_signal(pas, -20 if pas else None)
    t.set_read_counts_assigned(50)
    return t


def test_a_polyA_site_or_a_PAS_hexamer_is_needed():
    site, signal, neither = _model(polyA=True), _model(pas="AATAAA"), _model()
    spliced = _model(exons=((1000, 1200), (1800, 2000)))
    kept = TranscriptFiltering.filter_monoexonic_isoforms_by_terminal_evidence(
        [site, signal, neither, spliced]
    )
    assert kept == [site, signal, spliced]


def test_the_requirement_can_be_switched_off(monkeypatch):
    monkeypatch.setitem(LRAA_Globals.config, "require_terminal_evidence_for_monoexonic", False)
    models = [_model()]
    assert TranscriptFiltering.filter_monoexonic_isoforms_by_terminal_evidence(models) == models
