"""The bundled count-only gene set: immune counting in runs with no annotation.

resources/genome_builds/<build>/immune_genes.gtf.gz: for human-GRCh38, GENCODE v47's
IG/TR genes and pseudogenes, the genes inside the IG/TR locus spans, and the MHC genes
(util/misc/build_count_only_genes_bundle.py). LRAA uses it when a run has no annotation
and count_only_genes_gtf is unset, and refuses it for a genome of another assembly.
"""

import os
import sys

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import CountedGenes  # noqa: E402
import GenomeBuild  # noqa: E402
import LRAA_Globals  # noqa: E402


@pytest.fixture(autouse=True)
def clean_config():
    saved = dict(LRAA_Globals.config)
    yield
    LRAA_Globals.config.clear()
    LRAA_Globals.config.update(saved)


def _bundle():
    return GenomeBuild.immune_gtf("human-GRCh38")


def test_human_bundle_header_names_its_assembly():
    info = CountedGenes.bundle_header(_bundle())
    assert info["organism"] == "human" and info["assembly"] == "GRCh38"
    assert info["contig_lengths"]["chr14"] == 107043718
    assert info["contig_lengths"]["chr22"] == 50818468


def test_human_bundle_gives_the_whole_loci_and_mhc_genes():
    gs = CountedGenes.scan_gtf(_bundle(), species="human", extra=set())
    assert gs.loci[("IGH", "chr14", "-")] == [(105583731, 106875071)]
    assert gs.loci[("IGL", "chr22", "+")] == [(22030934, 22923034)]
    assert gs.loci[("TRA_TRD", "chr14", "+")] == [(21621838, 22552156)]
    assert gs.loci[("TRB", "chr7", "+")] == [(142299177, 142802748)]
    assert gs.loci[("TRG", "chr7", "-")] == [(38239580, 38368169)]
    assert gs.loci[("IGK", "chr2", "-")] == [(88857161, 89330429)]
    kinds = {}
    for (_gid, _c, _s), (_l, _r, kind, name) in gs.genes.items():
        kinds[name] = kind
    assert kinds["HLA-A"] == "mhc" and kinds["HLA-DRB1"] == "mhc"
    assert kinds["IGHM"] == "constant" and kinds["IGHGP"] == "pseudogene"
    assert kinds["PRSS1"] == "embedded" and kinds["IGLL5"] == "embedded"
    assert "HLA-DMA" not in kinds and "TRADD" not in kinds
    assert len(gs) == 633


def test_bundle_is_used_with_no_annotation(tmp_path):
    p = CountedGenes.prepare(
        None, None, False, str(tmp_path / "w"),
        genome_lengths={"chr22": 50818468, "chr19": 58617616},
    )
    mask = CountedGenes.load_mask_bed(p.mask_bed)
    assert ("chr22", "+") in mask
    assert 22030933 in mask[("chr22", "+")][0]
    assert p.gtf is None and os.path.exists(p.counted_gtf)


def test_bundle_is_not_used_when_the_run_has_an_annotation(tmp_path):
    gtf = tmp_path / "a.gtf"
    gtf.write_text('chr1\tT\texon\t1\t100\t.\t+\t.\tgene_id "g"; transcript_id "t"; gene_name "X"; gene_type "protein_coding";\n')
    assert CountedGenes.prepare(str(gtf), None, False, str(tmp_path / "w"),
                                genome_lengths={"chr22": 50818468}) is None


def test_another_assembly_is_refused(tmp_path):
    with pytest.raises(GenomeBuild.GenomeBuildMismatch, match="chr22"):
        CountedGenes.prepare(None, None, False, str(tmp_path / "w"),
                             genome_lengths={"chr22": 51304566})  # hg19


def test_genome_without_bundle_contigs_masks_nothing(tmp_path):
    assert CountedGenes.prepare(None, None, False, str(tmp_path / "w"),
                                genome_lengths={"SIRV1": 12000, "HLABC": 120000}) is None


def test_switch_and_genome_build_select_the_bundle(tmp_path):
    LRAA_Globals.config["count_only_genes_builtin"] = False
    assert CountedGenes.bundled_genes_gtf({"chr22": 50818468}) is None
    LRAA_Globals.config["count_only_genes_builtin"] = True
    for build in ("arabidopsis-TAIR10", "none"):
        LRAA_Globals.config["genome_build"] = build
        assert CountedGenes.bundled_genes_gtf({"chr22": 50818468}) is None
    LRAA_Globals.config["genome_build"] = "mouse-GRCm39"
    assert CountedGenes.bundled_genes_gtf({"chr12": 120092757}) == GenomeBuild.immune_gtf("mouse-GRCm39")
    LRAA_Globals.config["genome_build"] = "human-GRCh38"
    assert CountedGenes.bundled_genes_gtf({"chr22": 50818468}) == _bundle()
    # an explicit fallback annotation beats the preset, also under none
    own = tmp_path / "own.gtf"
    own.write_text('chr22\tT\texon\t1\t100\t.\t+\t.\tgene_id "g"; transcript_id "t";\n')
    LRAA_Globals.config["genome_build"] = "none"
    LRAA_Globals.config["count_only_genes_fallback_gtf"] = str(own)
    assert CountedGenes.bundled_genes_gtf({"chr22": 50818468}) == str(own)


def test_bundle_contigs_follow_the_genome_naming(tmp_path):
    # an Ensembl-named genome (22, not chr22): a renamed copy is used
    p = CountedGenes.bundled_genes_gtf({"22": 50818468, "6": 170805979}, str(tmp_path))
    assert p != _bundle() and p.startswith(str(tmp_path))
    contigs = {l.split("\t")[0] for l in open(p)}
    assert contigs == {"22", "6"}
    gs = CountedGenes.scan_gtf(p, species="human", extra=set())
    assert gs.loci[("IGL", "22", "+")] == [(22030934, 22923034)]
    # the same inputs give the same file
    assert CountedGenes.bundled_genes_gtf({"22": 50818468, "6": 170805979}, str(tmp_path)) == p
