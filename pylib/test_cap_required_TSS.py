#!/usr/bin/env python3
"""require_cap_for_new_TSS: which guide 5' ends are exempt, and sites too thin to judge."""

import os
import sys

import pytest

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import LRAA_Globals  # noqa: E402
from test_cap_signature_tss import _bare_graph, _tss, restore_config  # noqa: E402,F401
from Transcript import GTF_contig_to_transcripts  # noqa: E402


@pytest.mark.parametrize("policy,kept", [("reject", [1]), ("keep", [1, 2])])
def test_low_info_policy(restore_config, policy, kept):  # noqa: F811
    LRAA_Globals.config.update(
        {"require_cap_for_new_TSS": True, "require_cap_low_info_TSS": policy}
    )
    sg = _bare_graph()
    sg._guide_TSS_positions = []
    sites = [_tss(1000, 50, 0), _tss(3000, 10, 3), _tss(7000, 4, 0)]
    sg._TSS_objs = list(sites)
    sg._reject_uncapped_new_TSS(sites, 50)
    assert sg._TSS_objs == [sites[i] for i in kept]


@pytest.mark.parametrize("signature,kept", [("on", 1), ("auto", 2), ("off", 2)])
def test_gate_needs_a_library_known_to_carry_the_signature(
    restore_config, monkeypatch, signature, kept  # noqa: F811
):
    """An undetermined library leaves "auto": a strand's own contrast may switch the
    signature on, but must not reject sites."""
    LRAA_Globals.config.update(
        {
            "require_cap_for_new_TSS": True,
            "TSS_cap_signature": signature,
            "min_TSS_cap_informative_reads": 5,
        }
    )
    sg = _bare_graph()
    sg._guide_TSS_positions = []
    monkeypatch.setattr(
        sg, "_calibrate_TSS_cap_signature", lambda *a: (0, signature != "off", {})
    )
    sites = [_tss(1000, 0, 0), _tss(3000, 0, 0)]
    sg._TSS_objs = list(sites)
    counter = {1000: {(1, True): 40.0}, 3000: {(0, True): 40.0}}
    sg._assign_TSS_cap_counts("c", "+", counter, sites, 50)
    assert len(sg._TSS_objs) == kept


def test_unknown_policy_is_refused(restore_config):  # noqa: F811
    LRAA_Globals.config["require_cap_low_info_TSS"] = "maybe"
    with pytest.raises(ValueError):
        _bare_graph()._reject_uncapped_new_TSS([], 50)


def test_parsed_reference_has_no_TSS_key_and_LRAA_gtf_does(tmp_path):
    """What the exemption tells the two kinds of guide apart by."""
    gtf = tmp_path / "g.gtf"
    rows = []
    for tid, extra in (("ref", ""), ("yes", ' TSS "True";'), ("no", ' TSS "False";')):
        for ftype in ("transcript", "exon"):
            rows.append(
                f'chr1\tx\t{ftype}\t100\t900\t.\t+\t.\tgene_id "g"; transcript_id "{tid}";{extra}'
            )
    gtf.write_text("\n".join(rows) + "\n")
    parsed = GTF_contig_to_transcripts.parse_GTF_to_Transcripts(str(gtf))
    got = {
        t.get_transcript_id(): (
            t._imported_has_TSS is True or "TSS" not in (t.get_meta() or {})
        )
        for t in parsed["chr1"]
    }
    assert got == {"ref": True, "yes": True, "no": False}
