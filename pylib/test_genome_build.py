"""Genome-build presets (pylib/GenomeBuild.py, resources/genome_builds/)."""

import os
import subprocess
import sys

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import GenomeBuild  # noqa: E402
import LRAA_Globals  # noqa: E402
import RdnaMask  # noqa: E402

REPO = os.path.dirname(HERE)
BENCH_REFS = (
    "/home/unix/bhaas/projects/LRAA_PAPER_Analyses/Houlins_compiled_data/"
    "LRAA_manuscript_benchmarking/references"
)


@pytest.fixture(autouse=True)
def clean_config():
    saved = dict(LRAA_Globals.config)
    yield
    LRAA_Globals.config.clear()
    LRAA_Globals.config.update(saved)


def test_every_build_has_its_resources():
    for build in GenomeBuild.BUILDS:
        if build == "none":
            assert GenomeBuild.rdna_fasta(build) is None
            assert GenomeBuild.immune_gtf(build) is None
            assert GenomeBuild.contig_lengths(build) == {}
            continue
        assert os.path.exists(GenomeBuild.rdna_fasta(build))
        assert os.path.exists(GenomeBuild.rdna_fasta(build) + ".fai")
        assert GenomeBuild.contig_lengths(build)
    assert GenomeBuild.immune_gtf("human-GRCh38")
    assert GenomeBuild.immune_gtf("mouse-GRCm39") and GenomeBuild.immune_gtf("mouse-GRCm38")
    assert GenomeBuild.immune_gtf("arabidopsis-TAIR10") is None


def test_default_is_human_grch38_and_unknown_builds_are_refused():
    assert GenomeBuild.name() == "human-GRCh38"
    with pytest.raises(ValueError, match="hg38"):
        GenomeBuild.name("hg38")


def test_resolve_sets_organism_from_the_build():
    LRAA_Globals.config["genome_build"] = "mouse-GRCm38"
    assert GenomeBuild.resolve({"genome_build": "mouse-GRCm38"}) == "mouse-GRCm38"
    assert LRAA_Globals.config["organism"] == "mouse"
    LRAA_Globals.config["genome_build"] = "none"
    GenomeBuild.resolve({"genome_build": "none"})
    assert LRAA_Globals.config["organism"] is None


def test_an_explicit_organism_overrides_the_build_organism():
    LRAA_Globals.config.update(genome_build="none", organism="mouse")
    GenomeBuild.resolve({"genome_build": "none", "organism": "mouse"})
    assert (LRAA_Globals.config["genome_build"], LRAA_Globals.config["organism"]) == ("none", "mouse")


def test_organism_alone_picks_its_default_build():
    # a configuration written before genome_build existed
    for org, build in (("mouse", "mouse-GRCm39"), ("human", "human-GRCh38"), ("zebrafish", "none")):
        LRAA_Globals.config.update(genome_build="human-GRCh38", organism=org)
        assert GenomeBuild.resolve({"organism": org}) == build
        assert LRAA_Globals.config["organism"] == org


def test_rdna_override_beats_the_preset_also_under_none(tmp_path):
    own = tmp_path / "unit.fa"
    own.write_text(">u\nACGT\n")
    for build in ("human-GRCh38", "none"):
        LRAA_Globals.config["genome_build"] = build
        LRAA_Globals.config["rdna_mask_fasta"] = str(own)
        assert RdnaMask.resolve_rdna_fasta(None) == os.path.realpath(own)
        LRAA_Globals.config["rdna_mask_fasta"] = None
        assert RdnaMask.resolve_rdna_fasta(str(own)) == os.path.realpath(own)


def test_contig_aliases_cover_the_naming_styles():
    assert set(GenomeBuild.contig_aliases("chr1")) >= {"chr1", "1", "Chr1"}
    assert set(GenomeBuild.contig_aliases("Chr1")) >= {"chr1", "1", "Chr1"}
    assert set(GenomeBuild.contig_aliases("chrM")) >= {"MT", "chrM", "M"}
    assert GenomeBuild.match_contigs(["chr1", "chrM", "chr9"], ["1", "MT", "2"]) == {
        "chr1": "1", "chrM": "MT"}


def test_length_check_passes_with_any_chr_naming():
    human = GenomeBuild.contig_lengths("human-GRCh38")
    assert GenomeBuild.check_genome(human, "human-GRCh38") == len(human)
    ensembl = {k.replace("chrM", "MT").replace("chr", ""): v for k, v in human.items()}
    assert GenomeBuild.check_genome(ensembl, "human-GRCh38") == len(human)
    tair = GenomeBuild.contig_lengths("arabidopsis-TAIR10")
    assert GenomeBuild.check_genome({k.replace("Chr", ""): v for k, v in tair.items()},
                                    "arabidopsis-TAIR10") == len(tair)


def test_length_check_fails_on_another_assembly():
    mm10 = GenomeBuild.contig_lengths("mouse-GRCm38")
    with pytest.raises(GenomeBuild.GenomeBuildMismatch, match="mouse-GRCm39.*genome_build"):
        GenomeBuild.check_genome(mm10, "mouse-GRCm39")
    with pytest.raises(GenomeBuild.GenomeBuildMismatch, match="'none'"):
        GenomeBuild.check_genome({"chr1": 249250621}, "human-GRCh38")  # hg19
    # a human genome run as mouse
    with pytest.raises(GenomeBuild.GenomeBuildMismatch):
        GenomeBuild.check_genome(GenomeBuild.contig_lengths("human-GRCh38"), "mouse-GRCm39")


def test_slices_pass_but_other_organisms_fail():
    # a minigenome named after its chromosome (chr19, 2 Mb) is a slice
    assert GenomeBuild.check_genome({"chr19": 2000000}, "human-GRCh38") == 0
    assert GenomeBuild.check_genome(
        {"chr1": 10**6, "chr2": 10**6, "chr3": 10**6, "chrM": 16569}, "human-GRCh38") == 1
    # every whole genome fails every other build
    for g in ("human-GRCh38", "mouse-GRCm39", "mouse-GRCm38", "arabidopsis-TAIR10"):
        lengths = GenomeBuild.contig_lengths(g)
        for b in GenomeBuild.BUILDS:
            if b in (g, "none"):
                continue
            with pytest.raises(GenomeBuild.GenomeBuildMismatch):
                GenomeBuild.check_genome(lengths, b)


def test_test_fixture_genomes_pass_the_default_build():
    import glob
    # isfile: test run dirs under testing/ can hold dangling links to localized inputs
    fas = [p for p in glob.glob(os.path.join(REPO, "testing", "**", "*.fa"), recursive=True)
           if os.path.isfile(p) and os.path.getsize(p) < 50e6]
    assert fas
    for fa in fas:
        lengths, name = {}, None
        for line in open(fa):
            if line.startswith(">"):
                name = line[1:].split()[0]
                lengths[name] = 0
            elif name:
                lengths[name] += len(line.strip())
        GenomeBuild.check_genome(lengths, "human-GRCh38")


def test_length_check_skips_none_and_unrelated_references(caplog):
    assert GenomeBuild.check_genome({"chr1": 5}, "none") == 0
    # SIRVs, a minigenome: nothing to compare, passes with a warning
    assert GenomeBuild.check_genome({"SIRV1": 12000, "gene_x": 30000}, "human-GRCh38") == 0
    assert "cannot be checked" in caplog.text


def test_fai_lengths_reads_the_index_only(tmp_path):
    fa = tmp_path / "g.fa"
    fa.write_text(">chr1\nACGTACGT\n>chr2\nAC\n")
    assert GenomeBuild.fai_lengths(str(fa)) == {"chr1": 8, "chr2": 2}
    assert os.path.exists(str(fa) + ".fai")


@pytest.mark.parametrize("build,fai", [
    ("human-GRCh38", "4.cell_lines_pb/GRCh38_no_alt.fa.fai"),
    ("mouse-GRCm39", "1.isoseqsim_pb/Mouse/GRCm39.primary_assembly.genome.fa.fai"),
    ("arabidopsis-TAIR10", "1.isoseqsim_pb/Arabidopsis/Athaliana_447_TAIR10.fa.fai"),
])
def test_benchmark_references_pass_their_preset(build, fai):
    path = os.path.join(BENCH_REFS, fai)
    if not os.path.exists(path):
        pytest.skip("benchmark reference not on this machine")
    lengths = {}
    for line in open(path):
        f = line.split("\t")
        lengths[f[0]] = int(f[1])
    assert GenomeBuild.check_genome(lengths, build) == len(GenomeBuild.contig_lengths(build))
    for other in GenomeBuild.BUILDS:
        if other not in (build, "none") and GenomeBuild.match_contigs(
                GenomeBuild.contig_lengths(other), lengths):
            with pytest.raises(GenomeBuild.GenomeBuildMismatch):
                GenomeBuild.check_genome(lengths, other)


def test_bundled_rdna_units_match_their_readme():
    readme = open(os.path.join(REPO, "resources", "genome_builds", "README.md")).read()
    assert "X52322.1" in readme and "BK000964" in readme


def test_rdna_bed_script_takes_genome_build(tmp_path):
    # genome_build none: no unit, an empty bed and no minimap2 call
    fa = tmp_path / "g.fa"
    fa.write_text(">c\nACGT\n")
    out = tmp_path / "m.bed"
    r = subprocess.run(
        [sys.executable, os.path.join(REPO, "util", "build_rdna_mask_bed.py"),
         "--genome", str(fa), "--output", str(out), "--genome_build", "none"],
        capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    assert out.read_text() == ""


def test_immune_counting_is_on_by_default_where_the_build_has_immune_genes():
    import CountedGenes

    assert LRAA_Globals.config["count_only_immune_genes"] == "auto"
    expected = {"human-GRCh38": True, "mouse-GRCm39": True, "mouse-GRCm38": True,
                "arabidopsis-TAIR10": False, "none": False}
    for build, on in expected.items():
        LRAA_Globals.config["genome_build"] = build
        assert CountedGenes.enabled() is on, build
    # an explicit setting wins either way
    LRAA_Globals.config["genome_build"] = "none"
    LRAA_Globals.config["count_only_immune_genes"] = True
    assert CountedGenes.enabled() is True
    LRAA_Globals.config["genome_build"] = "human-GRCh38"
    LRAA_Globals.config["count_only_immune_genes"] = False
    assert CountedGenes.enabled() is False


def test_standalone_chunk_pipeline_accepts_the_default(tmp_path):
    import json
    import ChunkedRun

    cfg = tmp_path / "c.json"
    cfg.write_text(json.dumps({"count_only_immune_genes": "auto"}))
    ChunkedRun.refuse_standalone_counted_genes(ChunkedRun.default_args(worker_config_json=str(cfg)))


def _no_immune_gtf(tmp_path):
    g = tmp_path / "plain.gtf"
    g.write_text(
        'chr1\tx\tgene\t100\t900\t.\t+\t.\tgene_id "G1"; gene_name "ACTB"; gene_type "protein_coding";\n'
        'chr1\tx\ttranscript\t100\t900\t.\t+\t.\tgene_id "G1"; transcript_id "T1"; gene_name "ACTB";\n'
        'chr1\tx\texon\t100\t900\t.\t+\t.\tgene_id "G1"; transcript_id "T1"; gene_name "ACTB";\n'
    )
    return str(g)


@pytest.mark.parametrize("value, level", [("auto", "INFO"), (True, "WARNING")])
def test_no_immune_gene_found_is_info_by_default_and_a_warning_when_forced(
    tmp_path, caplog, value, level
):
    import logging
    import CountedGenes

    LRAA_Globals.config["genome_build"] = "human-GRCh38"
    LRAA_Globals.config["count_only_immune_genes"] = value
    caplog.set_level(logging.INFO)
    gtf = _no_immune_gtf(tmp_path)
    assert CountedGenes.prepare(gtf, None, False, str(tmp_path / "w")) is None
    recs = [r for r in caplog.records if "no immune gene was recognized" in r.getMessage()]
    assert [r.levelname for r in recs] == [level]
