"""Hybrid count-only masking: IG/TR loci masked whole, MHC genes by gene span.

count_only_mask_method {"ig_tr": "locus", "mhc": "gene_span"} (user decision
2026-12-21): reads between IG/TR segments no longer build models of their own, while
the other genes of the MHC region keep their isoform analysis.
"""

import os
import sys

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import CountedGenes  # noqa: E402
import LRAA_Globals  # noqa: E402


@pytest.fixture(autouse=True)
def clean_config():
    saved = {k: (dict(v) if isinstance(v, dict) else v) for k, v in LRAA_Globals.config.items()}
    yield
    LRAA_Globals.config.clear()
    LRAA_Globals.config.update(saved)


def _gtf(path, genes, typed=True):
    """genes: (contig, strand, lend, rend, gene_id, name, type)."""
    with open(path, "wt") as ofh:
        for contig, strand, lend, rend, gid, name, gtype in genes:
            attrs = 'gene_id "{}"; gene_name "{}";'.format(gid, name)
            if typed and gtype:
                attrs += ' gene_type "{}";'.format(gtype)
            for feat in ("gene", "transcript", "exon"):
                tx = "" if feat == "gene" else ' transcript_id "{}.1";'.format(gid)
                ofh.write("\t".join([contig, "T", feat, str(lend), str(rend), ".", strand,
                                     ".", attrs + tx]) + "\n")
    return str(path)


HUMAN = [
    # TRB locus on chr7 +: V, D, J, C; a lncRNA and PRSS1 between segments; an orphon
    # on chr9; TRADD (protein_coding, not TR) and a minus-strand gene inside the span
    ("chr7", "+", 1000, 1500, "gV1", "TRBV1", "TR_V_gene"),
    ("chr7", "+", 3000, 3400, "gPRSS1", "PRSS1", "protein_coding"),
    ("chr7", "+", 5000, 5500, "gV2", "TRBV2", "TR_V_pseudogene"),
    ("chr7", "+", 9000, 9050, "gD1", "TRBD1", "TR_D_gene"),
    ("chr7", "+", 9500, 9550, "gJ1", "TRBJ1-1", "TR_J_gene"),
    ("chr7", "+", 9700, 9900, "gLNC", "LNC-IN-JC", "lncRNA"),
    ("chr7", "+", 10000, 11000, "gC1", "TRBC1", "TR_C_gene"),
    ("chr7", "-", 4000, 4500, "gANTI", "ANTI", "protein_coding"),
    ("chr7", "+", 20000, 21000, "gOUT", "OUTSIDE", "protein_coding"),
    ("chr7", "+", 30000, 30500, "gTRADD", "TRADD", "protein_coding"),
    ("chr9", "+", 500, 900, "gOR", "TRBV20OR9-2", "TR_V_gene"),
    # TRA/TRD one locus on chr14 +
    ("chr14", "+", 100, 400, "gAV", "TRAV1-1", "TR_V_gene"),
    ("chr14", "+", 2000, 2400, "gDV", "TRDV2", "TR_V_gene"),
    ("chr14", "+", 4000, 4400, "gAC", "TRAC", "TR_C_gene"),
    # IGK with two segments 600 kb away on the same strand: two spans; a third member
    # alone further on keeps its gene span
    ("chr2", "+", 1000, 1400, "gKV1", "IGKV1-5", "IG_V_gene"),
    ("chr2", "+", 3000, 3400, "gKC", "IGKC", "IG_C_gene"),
    ("chr2", "+", 603000, 603400, "gKV2", "IGKV2D-40", "IG_V_gene"),
    ("chr2", "+", 604000, 604400, "gKV3", "IGKV2D-30", "IG_V_gene"),
    ("chr2", "+", 1500000, 1500400, "gKV4", "IGKV1D-8", "IG_V_gene"),
    # IGH: its locus on chr14 -, and two members on chr9, one of them a processed
    # pseudogene inside another gene (IGHEP2 in JAK2)
    ("chr14", "-", 50000, 50400, "gHM", "IGHM", "IG_C_gene"),
    ("chr14", "-", 60000, 60050, "gHJ", "IGHJ4", "IG_J_gene"),
    ("chr14", "-", 70000, 70400, "gHV", "IGHV3-23", "IG_V_gene"),
    ("chr9", "+", 5000, 9000, "gJAK2", "JAK2", "protein_coding"),
    ("chr9", "+", 6000, 6500, "gHEP2", "IGHEP2", "IG_C_pseudogene"),
    ("chr9", "+", 7000, 7400, "gHV9", "IGHV1-69", "IG_V_gene"),
    # MHC: HLA-A and HLA-B gene spans; TAP1 between them stays in the analysis
    ("chr6", "+", 1000, 3000, "gHA", "HLA-A", "protein_coding"),
    ("chr6", "+", 5000, 7000, "gTAP1", "TAP1", "protein_coding"),
    ("chr6", "+", 9000, 11000, "gHB", "HLA-B", "protein_coding"),
]


def _spans(gs):
    return {k: [(s + 1, e) for s, e in v] for k, v in gs.merged_spans().items()}


def test_human_locus_spans_and_mhc_gene_spans(tmp_path):
    gs = CountedGenes.scan_gtf(_gtf(tmp_path / "h.gtf", HUMAN), species="human", extra=set())
    assert gs.loci == {
        ("TRB", "chr7", "+"): [(1000, 11000)],
        ("TRA_TRD", "chr14", "+"): [(100, 4400)],
        ("IGH", "chr14", "-"): [(50000, 70400)],
        ("IGK", "chr2", "+"): [(1000, 3400), (603000, 604400)],
    }
    spans = _spans(gs)
    assert spans[("chr2", "+")] == [(1000, 3400), (603000, 604400), (1500000, 1500400)]
    # orphon and an off-locus IGH segment: own gene spans on chr9 (one IGH member there,
    # no locus, so JAK2 is not swallowed and the lone pseudogene is dropped)
    assert spans[("chr9", "+")] == [(500, 900), (7000, 7400)]
    # MHC: gene spans, TAP1's 5000-7000 not masked
    assert spans[("chr6", "+")] == [(1000, 3000), (9000, 11000)]
    assert spans[("chr7", "+")] == [(1000, 11000)]
    assert ("chr7", "-") not in spans            # the mask is stranded
    kinds = {k[0]: v[2] for k, v in gs.genes.items()}
    assert kinds["gC1"] == "constant" and kinds["gD1"] == "segment"
    assert kinds["gV2"] == "pseudogene"
    # genes inside the locus span on its strand are counted with it
    assert kinds["gPRSS1"] == "embedded" and kinds["gLNC"] == "embedded"
    for gid in ("gANTI", "gOUT", "gTRADD", "gTAP1", "gJAK2", "gHEP2"):
        assert gid not in kinds


def test_embedded_genes_can_be_left_in_the_analysis(tmp_path):
    LRAA_Globals.config["count_only_locus_count_embedded_genes"] = False
    gs = CountedGenes.scan_gtf(_gtf(tmp_path / "h.gtf", HUMAN), species="human", extra=set())
    assert "embedded" not in {v[2] for v in gs.genes.values()}
    assert _spans(gs)[("chr7", "+")] == [(1000, 11000)]


def test_gene_span_method_is_the_previous_mask(tmp_path):
    LRAA_Globals.config["count_only_mask_method"] = {
        "ig_tr": "gene_span", "mhc": "gene_span", "user": "gene_span"}
    gs = CountedGenes.scan_gtf(_gtf(tmp_path / "h.gtf", HUMAN), species="human", extra=set())
    assert gs.loci == {}
    kinds = {k[0]: v[2] for k, v in gs.genes.items()}
    assert "gV2" not in kinds and "gPRSS1" not in kinds        # no pseudogenes, embedded
    assert _spans(gs)[("chr7", "+")] == [(1000, 1500), (9000, 9050), (9500, 9550),
                                          (10000, 11000)]


def test_untyped_annotation_falls_back_to_names(tmp_path):
    """RefSeq-style: no gene_type. Names decide, strictly enough to skip TRADD etc."""
    gs = CountedGenes.scan_gtf(
        _gtf(tmp_path / "u.gtf", HUMAN, typed=False), species="human", extra=set())
    kinds = {k[0]: v[2] for k, v in gs.genes.items()}
    assert kinds["gC1"] == "constant" and kinds["gV1"] == "segment"
    assert kinds["gKC"] == "constant" and kinds["gAC"] == "constant"
    assert "gTRADD" not in kinds
    assert gs.loci[("TRB", "chr7", "+")] == [(1000, 11000)]


@pytest.mark.parametrize("name", ["TRADD", "Trdn", "TRDMT1", "IGHMBP2", "IGLL1", "IGLON5",
                                  "TRAF1", "TRAPPC1", "Igll1"])
def test_non_ig_tr_names_are_not_recognized_by_the_fallback(name):
    assert CountedGenes.classify_gene("g", name, None, "human") is None


@pytest.mark.parametrize("name,locus,kind", [
    ("IGHV1-2", "IGH", "segment"), ("IGHD1-1", "IGH", "segment"), ("IGHD", "IGH", "constant"),
    ("IGHG1", "IGH", "constant"), ("IGHA2", "IGH", "constant"), ("IGHM", "IGH", "constant"),
    ("IGKC", "IGK", "constant"), ("IGLC2", "IGL", "constant"), ("IGLJ1", "IGL", "segment"),
    ("TRDC", "TRA_TRD", "constant"), ("TRAJ8", "TRA_TRD", "segment"),
    ("TRBC2", "TRB", "constant"), ("TRGC1", "TRG", "constant"), ("TRGJP1", "TRG", "segment"),
    # mouse names
    ("Ighv1-2", "IGH", "segment"), ("Ighg2b", "IGH", "constant"), ("Igha", "IGH", "constant"),
    ("Igkc", "IGK", "constant"), ("Iglc1", "IGL", "constant"), ("Trbv13-1", "TRB", "segment"),
    ("Trgc4", "TRG", "constant"), ("Trdc", "TRA_TRD", "constant"), ("Traj2", "TRA_TRD", "segment"),
])
def test_name_fallback_places_human_and_mouse_genes(name, locus, kind):
    assert CountedGenes.ig_tr_locus(name) == locus
    assert CountedGenes.classify_gene("g", name, None, "human") == kind


def test_mouse_locus_and_mhc(tmp_path):
    genes = [
        ("chr6", "+", 1000, 1300, "mKV", "Igkv4-1", "IG_V_gene"),
        ("chr6", "+", 2000, 2300, "mGm", "Gm12345", "lncRNA"),
        ("chr6", "+", 5000, 5600, "mKC", "Igkc", "IG_C_gene"),
        ("chr17", "+", 1000, 3000, "mK1", "H2-K1", "protein_coding"),
        ("chr17", "+", 4000, 5000, "mKe6", "H2-Ke6", "protein_coding"),
    ]
    gs = CountedGenes.scan_gtf(_gtf(tmp_path / "m.gtf", genes), species="mouse", extra=set())
    assert gs.loci == {("IGK", "chr6", "+"): [(1000, 5600)]}
    kinds = {k[0]: v[2] for k, v in gs.genes.items()}
    assert kinds == {"mKV": "segment", "mGm": "embedded", "mKC": "constant", "mK1": "mhc"}
    assert _spans(gs)[("chr17", "+")] == [(1000, 3000)]


def test_prepare_masks_the_locus_and_counts_embedded_models(tmp_path):
    ref = _gtf(tmp_path / "h.gtf", HUMAN)
    p = CountedGenes.prepare(ref, None, True, str(tmp_path / "w"))
    mask = CountedGenes.load_mask_bed(p.mask_bed)
    assert mask[("chr7", "+")] == ([999], [11000])
    counted = open(p.counted_gtf).read()
    kept = open(p.gtf).read()
    for gid in ("gPRSS1", "gLNC", "gV2"):
        assert gid in counted and gid not in kept
    for gid in ("gTAP1", "gANTI", "gOUT"):
        assert gid in kept and gid not in counted


def test_reads_between_segments_are_masked_and_counted_or_unassigned(tmp_path):
    """Inside a masked locus: a read on an embedded gene or a pseudogene is counted on
    it; a read on no annotated exon (an intron between segments) is masked and left
    unassigned (gene-body counts, when on); nothing reaches isoform analysis."""
    import pysam
    import CountedGenesQuant
    import Util_funcs
    from test_counted_genes import make_read

    genes = [g for g in HUMAN if g[0] == "chr7"]
    ref = _gtf(tmp_path / "h.gtf", [("chr1",) + g[1:] for g in genes])
    fa = tmp_path / "g.fa"
    fa.write_text(">chr1\n" + "C" * 40000 + "\n")
    pysam.faidx(str(fa))
    header = pysam.AlignmentHeader.from_dict(
        {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 40000}]})
    reads = [("on_V", [(1000, 1400)]), ("on_prss1", [(3000, 3300)]),
             ("on_pseudo", [(5000, 5400)]), ("between", [(7000, 7400)]),
             ("on_lnc", [(9700, 9890)]), ("on_C", [(10000, 10900)]),
             ("outside", [(20000, 20500)])]
    bam = str(tmp_path / "r.bam")
    with pysam.AlignmentFile(bam, "wb", header=header) as out:
        for name, blocks in reads:
            out.write(make_read(header, name, blocks, "+"))
    pysam.index(bam)

    p = CountedGenes.prepare(ref, None, True, str(tmp_path / "w"))
    CountedGenes.activate_mask(p.mask_bed)
    with pysam.AlignmentFile(bam) as fh:
        masked = {r.query_name for r in fh if Util_funcs.quant_discard_reason(r) == "counted_gene"}
    assert masked == {n for n, _ in reads} - {"outside"}

    track = tmp_path / "t.tsv"
    with open(track, "wt") as fh:
        res = CountedGenesQuant.count(p, bam, str(fa), 100, fh)
    by_read = {l.split("\t")[5]: l.split("\t")[1] for l in open(track)}
    assert by_read == {"on_V": "gV1.1", "on_prss1": "gPRSS1.1", "on_pseudo": "gV2.1",
                       "on_lnc": "gLNC.1", "on_C": "gC1.1"}
    st = res.stats[("chr1", "+")]
    assert (st["reads"], st["assigned"], st["not_exonic"]) == (6, 5, 1)


def test_tagged_models_of_an_lraa_gtf_keep_their_kinds(tmp_path):
    """An LRAA GTF holds only the models with reads; its tagged pseudogene and embedded
    models are kept as tagged, masked by their own spans, and give no locus."""
    path = tmp_path / "lraa.gtf"
    rows = [("chr7", "+", 1000, 1500, "TRBV1^gV1", "pseudogene"),
            ("chr7", "+", 3000, 3400, "PRSS1^gPRSS1", "embedded"),
            ("chr7", "+", 10000, 11000, "TRBC1^gC1", "constant")]
    with open(path, "wt") as ofh:
        for contig, strand, lend, rend, gid, kind in rows:
            attrs = 'gene_id "{}"; transcript_id "{}.1"; counted_gene "{}";'.format(gid, gid, kind)
            for feat in ("transcript", "exon"):
                ofh.write("\t".join([contig, "LRAA", feat, str(lend), str(rend), ".", strand,
                                     ".", attrs]) + "\n")
    for method in ("locus", "gene_span"):
        LRAA_Globals.config["count_only_mask_method"] = {"ig_tr": method, "mhc": "gene_span"}
        gs = CountedGenes.scan_gtf(str(path), species="human", extra=set())
        assert {k[0]: v[2] for k, v in gs.genes.items()} == {
            "TRBV1^gV1": "pseudogene", "PRSS1^gPRSS1": "embedded", "TRBC1^gC1": "constant"}
        assert gs.loci == {}
        assert _spans(gs)[("chr7", "+")] == [(1000, 1500), (3000, 3400), (10000, 11000)]
