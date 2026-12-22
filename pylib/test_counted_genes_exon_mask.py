"""Count-only masking: IG/TR genes by their exons, MHC genes by gene span.

count_only_mask_method {"ig_tr": "exon", "mhc": "gene_span"} (user decision
2026-12-21): a read is masked when it has enough aligned bases on the exons of an IG/TR
gene or pseudogene segment; the other genes inside the IG/TR loci are assembled as
usual, and the other genes of the MHC region keep their isoform analysis.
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
    """genes: (contig, strand, lend, rend, gene_id, name, type[, exons]); exons default
    to the one exon lend-rend."""
    with open(path, "wt") as ofh:
        for g in genes:
            contig, strand, lend, rend, gid, name, gtype = g[:7]
            exons = g[7] if len(g) > 7 else [(lend, rend)]
            attrs = 'gene_id "{}"; gene_name "{}";'.format(gid, name)
            if typed and gtype:
                attrs += ' gene_type "{}";'.format(gtype)
            tx = ' transcript_id "{}.1";'.format(gid)
            rows = [("gene", lend, rend, ""), ("transcript", lend, rend, tx)]
            rows += [("exon", el, er, tx) for el, er in exons]
            for feat, l, r, t in rows:
                ofh.write("\t".join([contig, "T", feat, str(l), str(r), ".", strand,
                                     ".", attrs + t]) + "\n")
    return str(path)


HUMAN = [
    # TRB locus on chr7 +: V, D, J, C (C with two exons); a lncRNA and PRSS1 between
    # segments; an orphon on chr9; TRADD (protein_coding, not TR) and a minus-strand
    # gene
    ("chr7", "+", 1000, 1500, "gV1", "TRBV1", "TR_V_gene", [(1000, 1100), (1300, 1500)]),
    ("chr7", "+", 3000, 3400, "gPRSS1", "PRSS1", "protein_coding"),
    ("chr7", "+", 5000, 5500, "gV2", "TRBV2", "TR_V_pseudogene"),
    ("chr7", "+", 9000, 9050, "gD1", "TRBD1", "TR_D_gene"),
    ("chr7", "+", 9500, 9550, "gJ1", "TRBJ1-1", "TR_J_gene"),
    ("chr7", "+", 9700, 9900, "gLNC", "LNC-IN-JC", "lncRNA"),
    ("chr7", "+", 10000, 11000, "gC1", "TRBC1", "TR_C_gene", [(10000, 10400), (10800, 11000)]),
    ("chr7", "-", 4000, 4500, "gANTI", "ANTI", "protein_coding"),
    ("chr7", "+", 20000, 21000, "gOUT", "OUTSIDE", "protein_coding"),
    ("chr7", "+", 30000, 30500, "gTRADD", "TRADD", "protein_coding"),
    ("chr9", "+", 500, 900, "gOR", "TRBV20OR9-2", "TR_V_gene"),
    # IGH on chr14 -, and on chr9 a processed pseudogene in a JAK2 intron (kept, its
    # exon overlaps no JAK2 exon) and one over a JAK2 exon (dropped)
    ("chr14", "-", 50000, 50400, "gHM", "IGHM", "IG_C_gene"),
    ("chr14", "-", 70000, 70400, "gHV", "IGHV3-23", "IG_V_gene"),
    ("chr9", "+", 5000, 9000, "gJAK2", "JAK2", "protein_coding", [(5000, 5200), (8000, 9000)]),
    ("chr9", "+", 6000, 6500, "gHEP2", "IGHEP2", "IG_C_pseudogene"),
    ("chr9", "+", 8500, 8700, "gHEPX", "IGHEPX1", "IG_C_pseudogene"),
    # MHC: HLA-A (two exons) and HLA-B gene spans; TAP1 between them stays
    ("chr6", "+", 1000, 3000, "gHA", "HLA-A", "protein_coding", [(1000, 1200), (2800, 3000)]),
    ("chr6", "+", 5000, 7000, "gTAP1", "TAP1", "protein_coding"),
    ("chr6", "+", 9000, 11000, "gHB", "HLA-B", "protein_coding"),
]


def _spans(gs):
    return {k: [(s + 1, e) for s, e in v] for k, v in gs.mask_spans().items()}


def test_ig_tr_exons_and_mhc_gene_spans(tmp_path):
    gs = CountedGenes.scan_gtf(_gtf(tmp_path / "h.gtf", HUMAN), species="human", extra=set())
    spans = _spans(gs)
    # IG/TR: exons only, pseudogene included; PRSS1 and the lncRNA are not masked
    assert spans[("chr7", "+")] == [(1000, 1100), (1300, 1500), (5000, 5500), (9000, 9050),
                                    (9500, 9550), (10000, 10400), (10800, 11000)]
    assert ("chr7", "-") not in spans            # the mask is stranded
    # orphon and the intronic pseudogene; the one over a JAK2 exon is dropped
    assert spans[("chr9", "+")] == [(500, 900), (6000, 6500)]
    # MHC: whole gene spans (intron included), TAP1's 5000-7000 not masked
    assert spans[("chr6", "+")] == [(1000, 3000), (9000, 11000)]
    kinds = {k[0]: v[2] for k, v in gs.genes.items()}
    assert kinds["gC1"] == "constant" and kinds["gD1"] == "segment"
    assert kinds["gV2"] == "pseudogene" and kinds["gHEP2"] == "pseudogene"
    for gid in ("gPRSS1", "gLNC", "gANTI", "gOUT", "gTRADD", "gTAP1", "gJAK2", "gHEPX"):
        assert gid not in kinds


def test_gene_span_method_masks_whole_ig_tr_genes(tmp_path):
    LRAA_Globals.config["count_only_mask_method"] = {
        "ig_tr": "gene_span", "mhc": "gene_span", "user": "gene_span"}
    gs = CountedGenes.scan_gtf(_gtf(tmp_path / "h.gtf", HUMAN), species="human", extra=set())
    assert _spans(gs)[("chr7", "+")] == [(1000, 1500), (5000, 5500), (9000, 9050),
                                          (9500, 9550), (10000, 11000)]


def test_mhc_can_be_masked_by_exons(tmp_path):
    LRAA_Globals.config["count_only_mask_method"] = {"ig_tr": "exon", "mhc": "exon"}
    gs = CountedGenes.scan_gtf(_gtf(tmp_path / "h.gtf", HUMAN), species="human", extra=set())
    assert _spans(gs)[("chr6", "+")][:2] == [(1000, 1200), (2800, 3000)]


def test_an_unknown_mask_method_is_refused(tmp_path):
    LRAA_Globals.config["count_only_mask_method"] = {"ig_tr": "locus"}
    with pytest.raises(ValueError, match="exon"):
        CountedGenes.scan_gtf(_gtf(tmp_path / "h.gtf", HUMAN), species="human",
                              extra=set()).mask_spans()


def test_untyped_annotation_falls_back_to_names(tmp_path):
    """RefSeq-style: no gene_type. Names decide, strictly enough to skip TRADD etc."""
    gs = CountedGenes.scan_gtf(
        _gtf(tmp_path / "u.gtf", HUMAN, typed=False), species="human", extra=set())
    kinds = {k[0]: v[2] for k, v in gs.genes.items()}
    assert kinds["gC1"] == "constant" and kinds["gV1"] == "segment"
    assert "gTRADD" not in kinds and "gPRSS1" not in kinds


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


def test_mouse_exons_and_mhc(tmp_path):
    genes = [
        ("chr6", "+", 1000, 1300, "mKV", "Igkv4-1", "IG_V_gene"),
        ("chr6", "+", 2000, 2300, "mGm", "Gm12345", "lncRNA"),
        ("chr6", "+", 5000, 5600, "mKC", "Igkc", "IG_C_gene"),
        ("chr17", "+", 1000, 3000, "mK1", "H2-K1", "protein_coding"),
        ("chr17", "+", 4000, 5000, "mKe6", "H2-Ke6", "protein_coding"),
    ]
    gs = CountedGenes.scan_gtf(_gtf(tmp_path / "m.gtf", genes), species="mouse", extra=set())
    kinds = {k[0]: v[2] for k, v in gs.genes.items()}
    assert kinds == {"mKV": "segment", "mKC": "constant", "mK1": "mhc"}
    assert _spans(gs)[("chr6", "+")] == [(1000, 1300), (5000, 5600)]
    assert _spans(gs)[("chr17", "+")] == [(1000, 3000)]


def test_prepare_masks_exons_and_leaves_embedded_genes_in_the_analysis(tmp_path):
    ref = _gtf(tmp_path / "h.gtf", HUMAN)
    p = CountedGenes.prepare(ref, None, True, str(tmp_path / "w"))
    mask = CountedGenes.load_mask_bed(p.mask_bed)
    assert mask[("chr7", "+")][0][:2] == [999, 1299]
    counted = open(p.counted_gtf).read()
    kept = open(p.gtf).read()
    for gid in ("gV2", "gC1", "gHEP2"):
        assert gid in counted and gid not in kept
    for gid in ("gPRSS1", "gLNC", "gTAP1", "gANTI", "gOUT", "gHEPX"):
        assert gid in kept and gid not in counted


def test_reads_on_segment_exons_are_masked_and_the_rest_assembled(tmp_path):
    """A read on an IG/TR exon (segment or pseudogene) is masked and counted on it; a
    read on an embedded gene or in an intron between segments is not masked and stays
    in the isoform analysis."""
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
    reads = [("on_V", [(1000, 1100), (1300, 1500)]), ("on_prss1", [(3000, 3300)]),
             ("on_pseudo", [(5000, 5400)]), ("between", [(7000, 7400)]),
             ("on_lnc", [(9700, 9890)]), ("on_C", [(10000, 10400)]),
             ("C_intron", [(10450, 10750)]), ("outside", [(20000, 20500)])]
    bam = str(tmp_path / "r.bam")
    with pysam.AlignmentFile(bam, "wb", header=header) as out:
        for name, blocks in reads:
            out.write(make_read(header, name, blocks, "+"))
    pysam.index(bam)

    p = CountedGenes.prepare(ref, None, True, str(tmp_path / "w"))
    CountedGenes.activate_mask(p.mask_bed)
    with pysam.AlignmentFile(bam) as fh:
        masked = {r.query_name for r in fh if Util_funcs.quant_discard_reason(r) == "counted_gene"}
    assert masked == {"on_V", "on_pseudo", "on_C"}

    track = tmp_path / "t.tsv"
    with open(track, "wt") as fh:
        res = CountedGenesQuant.count(p, bam, str(fa), 100, fh)
    by_read = {l.split("\t")[5]: l.split("\t")[1] for l in open(track)}
    assert by_read == {"on_V": "gV1.1", "on_pseudo": "gV2.1", "on_C": "gC1.1"}
    st = res.stats[("chr1", "+")]
    assert (st["reads"], st["assigned"]) == (3, 3)


def test_tagged_models_of_an_lraa_gtf_keep_their_kinds(tmp_path):
    """An LRAA GTF holds only the models with reads; its tagged models are kept as
    tagged and masked by their own exons (IG/TR) or spans."""
    path = tmp_path / "lraa.gtf"
    rows = [("chr7", "+", 1000, 1500, "TRBV1^gV1", "pseudogene", [(1000, 1100), (1300, 1500)]),
            ("chr7", "+", 10000, 11000, "TRBC1^gC1", "constant", [(10000, 11000)]),
            ("chr6", "+", 1000, 3000, "HLA-A^gHA", "mhc", [(1000, 1200), (2800, 3000)])]
    with open(path, "wt") as ofh:
        for contig, strand, lend, rend, gid, kind, exons in rows:
            attrs = 'gene_id "{}"; transcript_id "{}.1"; counted_gene "{}";'.format(gid, gid, kind)
            ofh.write("\t".join([contig, "LRAA", "transcript", str(lend), str(rend), ".", strand,
                                 ".", attrs]) + "\n")
            for el, er in exons:
                ofh.write("\t".join([contig, "LRAA", "exon", str(el), str(er), ".", strand,
                                     ".", attrs]) + "\n")
    gs = CountedGenes.scan_gtf(str(path), species="human", extra=set())
    assert {k[0]: v[2] for k, v in gs.genes.items()} == {
        "TRBV1^gV1": "pseudogene", "TRBC1^gC1": "constant", "HLA-A^gHA": "mhc"}
    spans = _spans(gs)
    assert spans[("chr7", "+")] == [(1000, 1100), (1300, 1500), (10000, 11000)]
    assert spans[("chr6", "+")] == [(1000, 3000)]


# ---- overlap rule: >= counted_genes_min_overlap_bp aligned bases, OR the exon covered
# start to end (short J/D exons) ----

def _rule_read(blocks, deletion_at=None):
    import pysam

    header = pysam.AlignmentHeader.from_dict({"SQ": [{"SN": "chr1", "LN": 100000}]})
    a = pysam.AlignedSegment(header)
    a.query_name = "r"
    a.flag = 0
    a.reference_id = 0
    a.reference_start = blocks[0][0] - 1
    a.mapping_quality = 60
    cigar = []
    for i, (l, r) in enumerate(blocks):
        if i:
            cigar.append((3, l - blocks[i - 1][1] - 1))
        n = r - l + 1
        if deletion_at is not None and i == 0:
            d = deletion_at - l
            cigar += [(0, d), (2, 2), (0, n - d - 2)]
        else:
            cigar.append((0, n))
    a.cigartuples = cigar
    n = sum(op_len for op, op_len in cigar if op == 0)
    a.query_sequence = "C" * n
    a.query_qualities = pysam.qualitystring_to_array("I" * n)
    return a


# a 47-bp J exon at 1-based 5001-5047 (0-based half-open 5000-5047) and a 300-bp exon
J_EXON = {("chr1", "+"): ([5000, 8000], [5047, 8300])}


def test_a_short_exon_covered_start_to_end_is_masked():
    # 47 bp, under the 50 bp floor, but the read covers it end to end
    read = _rule_read([(4950, 5100)])
    assert CountedGenes.read_is_masked(read, "+", J_EXON, min_overlap_bp=50)
    # spliced: the exon sits inside one aligned segment
    read = _rule_read([(4990, 5060), (6000, 6100)])
    assert CountedGenes.read_is_masked(read, "+", J_EXON, min_overlap_bp=50)
    # a small deletion inside the exon does not break the coverage
    read = _rule_read([(4950, 5100)], deletion_at=5020)
    assert CountedGenes.read_is_masked(read, "+", J_EXON, min_overlap_bp=50)


def test_a_partial_overlap_of_a_short_exon_is_not_masked():
    # 30 bp into the 47-bp exon: neither rule
    read = _rule_read([(4900, 5030)])
    assert not CountedGenes.read_is_masked(read, "+", J_EXON, min_overlap_bp=50)
    # an intron across the exon's middle: aligned on both edges but not start to end
    read = _rule_read([(4990, 5020), (5040, 5200)])
    assert not CountedGenes.read_is_masked(read, "+", J_EXON, min_overlap_bp=50)
    # other strand
    read = _rule_read([(4950, 5100)])
    assert not CountedGenes.read_is_masked(read, "-", J_EXON, min_overlap_bp=50)


def test_fifty_aligned_bases_in_a_long_exon_are_masked():
    read = _rule_read([(8251, 8400)])  # 50 bp of the 300-bp exon
    assert CountedGenes.read_is_masked(read, "+", J_EXON, min_overlap_bp=50)
    read = _rule_read([(8252, 8400)])  # 49 bp, exon not covered
    assert not CountedGenes.read_is_masked(read, "+", J_EXON, min_overlap_bp=50)


def test_read_covers_a_span():
    assert CountedGenes.read_covers_a_span(_rule_read([(4950, 5100)]), "+", J_EXON)
    assert not CountedGenes.read_covers_a_span(_rule_read([(4900, 5030)]), "+", J_EXON)
    assert not CountedGenes.read_covers_a_span(_rule_read([(4950, 5100)]), "+", None)
