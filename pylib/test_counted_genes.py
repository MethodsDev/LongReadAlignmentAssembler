"""Count-only immune genes: recognition, mask, counting, fold-in, merge, organism."""

import csv
import gzip
import json
import os
import subprocess
import sys

import pysam
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
sys.path.insert(0, HERE)

import CountedGenes  # noqa: E402
import CountedGenesQuant  # noqa: E402
import LRAA_Globals  # noqa: E402
import RdnaMask  # noqa: E402
import Util_funcs  # noqa: E402

GENES = [
    # gene id, name, biotype, strand, {transcript: exons}
    ("ENSG0C", "IGKC", "IG_C_gene", "-", {"C.1": [(1001, 1400)]}),
    ("ENSG0V", "IGKV1", "IG_V_gene", "-", {"V.1": [(9001, 9600)]}),
    ("ENSG0H", "HLA-A", "protein_coding", "+",
     {"H.1": [(20001, 20200), (20401, 20600), (20801, 21000)],
      "H.2": [(20001, 20200), (20801, 21000)]}),
    ("ENSG0D", "HLA-DMA", "protein_coding", "+", {"D.1": [(30001, 30500)]}),
    ("ENSG0P", "PLAIN", "protein_coding", "+", {"P.1": [(40001, 40500), (41001, 41500)]}),
]


def gtf_line(feature, lend, rend, strand, attrs, source="HAVANA"):
    text = " ".join('{} "{}";'.format(k, v) for k, v in attrs.items())
    return "\t".join(["chr1", source, feature, str(lend), str(rend), ".", strand, ".", text]) + "\n"


def write_reference(path):
    with open(path, "wt") as ofh:
        for gid, name, biotype, strand, txs in GENES:
            base = {"gene_id": gid, "gene_type": biotype, "gene_name": name}
            ends = [x for ex in txs.values() for e in ex for x in e]
            ofh.write(gtf_line("gene", min(ends), max(ends), strand, base))
            for tid, exons in txs.items():
                a = dict(base, transcript_id=tid)
                ofh.write(gtf_line("transcript", exons[0][0], exons[-1][1], strand, a))
                for l, r in exons:
                    ofh.write(gtf_line("exon", l, r, strand, a))
    return str(path)


def make_read(header, name, blocks, strand, nm=0, flag=0):
    a = pysam.AlignedSegment(header)
    a.query_name = name
    a.flag = flag | (16 if strand == "-" else 0)
    a.reference_id = 0
    a.reference_start = blocks[0][0] - 1
    a.mapping_quality = 60
    cigar = []
    for i, (l, r) in enumerate(blocks):
        if i:
            cigar.append((3, l - blocks[i - 1][1] - 1))
        cigar.append((0, r - l + 1))
    a.cigartuples = cigar
    n = sum(r - l + 1 for l, r in blocks)
    a.query_sequence = "C" * n
    a.query_qualities = pysam.qualitystring_to_array("I" * n)
    a.set_tag("NM", nm)
    return a


READS = [
    # V-C rearranged, intron far over the cap, in two mask spans: one count, on IGKC
    ("vc", [(1001, 1390), (9001, 9500)], "-", 0, 0),
    # 10% mismatches: the HiFi floor would drop it
    ("hla_diverged", [(20001, 20200), (20401, 20600), (20801, 21000)], "+", 60, 0),
    ("hla_h2", [(20001, 20200), (20801, 21000)], "+", 0, 0),
    ("v_only", [(9001, 9400)], "-", 0, 0),
    # opposite strand, and a gene on neither list: not masked
    ("antisense", [(20001, 20200)], "-", 0, 0),
    ("dma", [(30001, 30400)], "+", 0, 0),
    ("plain", [(40001, 40500), (41001, 41500)], "+", 0, 0),
    # mostly intronic in HLA-A
    ("intronic", [(20190, 20395)], "+", 0, 0),
    # spans HLA-A with its intron only
    ("over", [(19001, 19400), (22001, 22400)], "+", 0, 0),
    ("secondary", [(20001, 20200)], "+", 0, 256),
]


@pytest.fixture
def data(tmp_path):
    ref = write_reference(tmp_path / "ref.gtf")
    fa = tmp_path / "g.fa"
    fa.write_text(">chr1\n" + "C" * 50000 + "\n")
    pysam.faidx(str(fa))
    header = pysam.AlignmentHeader.from_dict(
        {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 50000}]}
    )
    bam = str(tmp_path / "r.bam")
    with pysam.AlignmentFile(bam, "wb", header=header) as out:
        for r in sorted(
            (make_read(header, n, b, s, nm, fl) for n, b, s, nm, fl in READS),
            key=lambda r: r.reference_start,
        ):
            out.write(r)
    pysam.index(bam)
    return {"ref": ref, "fa": str(fa), "bam": bam, "dir": tmp_path}


@pytest.fixture(autouse=True)
def clean_config():
    saved = dict(LRAA_Globals.config)
    yield
    LRAA_Globals.config.clear()
    LRAA_Globals.config.update(saved)


def counts(data, prepared, **kw):
    track = data["dir"] / "track.tsv"
    with open(track, "wt") as fh:
        res = CountedGenesQuant.count(prepared, data["bam"], data["fa"], 100, fh, **kw)
    rows = [l.rstrip("\n").split("\t") for l in open(track)]
    return res, {r[5]: r for r in rows}, rows


def test_gene_recognition_is_by_biotype_and_explicit_mhc_names():
    f = CountedGenes.classify_gene
    assert f("g", "IGHM", "IG_C_gene", "human") == "constant"
    assert f("g", "TRBV2", "TR_V_gene", "human") == "segment"
    assert f("g", "IGKV1", "IG_V_pseudogene", "human") == "pseudogene"
    assert f("g", "TRADD", "protein_coding", "human") is None
    assert f("g", "HLA-DRB1", "protein_coding", "human") == "mhc"
    assert f("g", "HLA-DMA", "protein_coding", "human") is None
    assert f("g", "H2-K1", "protein_coding", "human") is None
    assert f("g", "H2-K1", "protein_coding", "mouse") == "mhc"
    assert f("g", "H2-Ke6", "protein_coding", "mouse") is None
    assert f("ENSG9.4", "KIR", "protein_coding", "human", {"ENSG9"}) == "user"


def test_prepare_takes_the_genes_out_of_the_annotation(data):
    p = CountedGenes.prepare(data["ref"], None, True, str(data["dir"] / "w"))
    kept, counted = open(p.gtf).read(), open(p.counted_gtf).read()
    assert "PLAIN" in kept and "HLA-DMA" in kept
    assert "IGKC" not in kept and "HLA-A" not in kept
    assert "IGKC" in counted and "HLA-A" in counted and "PLAIN" not in counted
    assert p.emit_zeros
    # the same inputs give the same files, which resumed runs are keyed on
    before = os.stat(p.gtf).st_mtime_ns
    q = CountedGenes.prepare(data["ref"], None, True, str(data["dir"] / "w"))
    assert (q.gtf, q.mask_bed) == (p.gtf, p.mask_bed)
    assert os.stat(q.gtf).st_mtime_ns == before


def test_prepare_without_annotation_or_immune_genes_is_off(data):
    # no annotation: the genome build's bundled set (test_counted_genes_bundle.py),
    # unless it is switched off or the build bundles none
    LRAA_Globals.config["count_only_genes_builtin"] = False
    assert CountedGenes.prepare(None, None, False, str(data["dir"] / "w")) is None
    LRAA_Globals.config["count_only_genes_builtin"] = True
    LRAA_Globals.config["genome_build"] = "none"
    assert CountedGenes.prepare(None, None, False, str(data["dir"] / "w")) is None
    LRAA_Globals.config["genome_build"] = "human-GRCh38"
    plain = data["dir"] / "plain.gtf"
    plain.write_text("".join(l for l in open(data["ref"]) if "PLAIN" in l))
    assert CountedGenes.prepare(str(plain), None, False, str(data["dir"] / "w")) is None


def test_mask_is_stranded_and_ignores_introns(data):
    p = CountedGenes.prepare(data["ref"], None, False, str(data["dir"] / "w"))
    LRAA_Globals.config["min_per_id"] = 97

    def reasons():
        with pysam.AlignmentFile(data["bam"]) as bam:
            return {r.query_name: Util_funcs.quant_discard_reason(r) for r in bam}

    off = reasons()
    assert off["vc"] is None and off["hla_diverged"] == "low_perID"
    CountedGenes.activate_mask(p.mask_bed)
    on = reasons()
    masked = {n for n, r in on.items() if r == "counted_gene"}
    assert masked == {"vc", "hla_diverged", "hla_h2", "v_only", "intronic"}
    assert {n: r for n, r in on.items() if n not in masked} == {
        n: r for n, r in off.items() if n not in masked
    }


def test_mask_shifted_to_a_chunk_masks_the_same_bases(data):
    p = CountedGenes.prepare(data["ref"], None, False, str(data["dir"] / "w"))
    bed = CountedGenes.shift_mask_bed(
        p.mask_bed, "chr1", 5000, "mini", str(data["dir"] / "c")
    )
    mask = CountedGenes.load_mask_bed(bed)
    # IGKV1's exon (9001-9600 on -; IGKC ends before the chunk); HLA-A its gene span
    assert mask == {("mini", "-"): ([4000], [4600]), ("mini", "+"): ([15000], [16000])}
    assert CountedGenes.shift_mask_bed(p.mask_bed, "chr2", 0, "m", str(data["dir"] / "c")) is None


def test_every_masked_read_is_counted_once_or_reported_unassigned(data):
    p = CountedGenes.prepare(data["ref"], None, True, str(data["dir"] / "w"))
    res, by_read, rows = counts(data, p)
    assert len(rows) == len(by_read) == 4
    assert by_read["vc"][1] == "C.1"
    assert by_read["v_only"][1] == "V.1"
    assert by_read["hla_diverged"][1] == "H.1" and by_read["hla_diverged"][9] == "1"
    assert by_read["hla_h2"][1] == "H.2"
    assert by_read["vc"][0] == "IGKC^ENSG0C"
    n = {k: sum(s[k] for s in res.stats.values()) for k in ("reads", "assigned", "not_exonic")}
    assert n == {"reads": 5, "assigned": 4, "not_exonic": 1}
    # quant-only reports the whole annotation of these genes
    assert {r["transcript_id"] for r in res.quant_rows} == {"C.1", "V.1", "H.1", "H.2"}


def test_discovery_reports_supported_models_and_rehomes_the_rest(data):
    p = CountedGenes.prepare(data["ref"], None, False, str(data["dir"] / "w"))
    res, by_read, rows = counts(data, p, min_isoform_fraction=0.6)
    # H.1 and H.2 hold half of HLA-A each, both the top: both stay
    assert {r["transcript_id"] for r in res.quant_rows} == {"C.1", "V.1", "H.1", "H.2"}
    assert len(rows) == 4
    assert all(float(r["all_reads"]) > 0 for r in res.quant_rows)


def test_scope_restricts_contig_strand_and_region(data):
    p = CountedGenes.prepare(data["ref"], None, False, str(data["dir"] / "w"))
    assert set(counts(data, p, scope=({"chr1"}, "+", None))[1]) == {"hla_diverged", "hla_h2"}
    assert {"v_only", "hla_diverged", "hla_h2"} <= set(
        counts(data, p, scope=({"chr1"}, None, (8000, 25000)))[1]
    )
    assert counts(data, p, scope=({"chr2"}, None, None))[2] == []


def lraa_gtf(path, res):
    with open(path, "wt") as ofh:
        ofh.write("# LRAA\n")
        for m in res.models:
            ofh.write(m.to_GTF_format() + "\n")


def test_fold_in_and_reuse_of_the_lraa_gtf_as_a_guide(data):
    d = data["dir"]
    p = CountedGenes.prepare(data["ref"], None, False, str(d / "w"))
    header = ["gene_id", "transcript_id", "uniq_reads", "all_reads", "isoform_fraction",
              "unique_gene_read_fraction", "TPM", "exons", "introns", "splice_hash_code",
              "RPM_total_reads", "uniq_FSM_reads", "has_FSM_read"]
    quant, track, gtf = str(d / "o.quant.expr"), str(d / "o.tracking.gz"), str(d / "o.gtf")
    with open(quant, "wt") as fh:
        fh.write("# LRAA version x\n" + "\t".join(header) + "\n")
        fh.write("\t".join(["P", "P.1", "4", "4.0", "1", "1", "1000000.000"] + [""] * 6) + "\n")
    with gzip.open(track, "wt") as fh:
        fh.write("h\n")
    open(gtf, "wt").close()
    CountedGenesQuant.fold_in(p, data["bam"], data["fa"], 100, quant, track, gtf_path=gtf)
    rows = list(csv.DictReader((l for l in open(quant) if l[0] != "#"), delimiter="\t"))
    assert open(quant).readline().startswith("# LRAA version")
    assert sum(float(r["all_reads"]) for r in rows) == 8
    assert sum(float(r["TPM"]) for r in rows) == pytest.approx(1e6, abs=1)
    assert len(gzip.open(track, "rt").readlines()) == 1 + 4

    # The GTF just written knows its count-only genes without the annotation, and with
    # the annotation the mask covers the annotation's genes too.
    q = CountedGenes.prepare(gtf, None, True, str(d / "w2"))
    assert "transcript" not in open(q.gtf).read()
    assert {m.get_transcript_id() for m in CountedGenesQuant.load_models(q.counted_gtf, {})} == {
        "C.1", "V.1", "H.1", "H.2"}
    r = CountedGenes.prepare(gtf, data["ref"], True, str(d / "w3"))
    assert open(r.mask_bed).read() == open(p.mask_bed).read()
    res, by_read, _ = counts(data, r)
    assert by_read["vc"][:2] == ["IGKC^ENSG0C", "C.1"]


def test_merge_carries_the_union_of_count_only_models(data):
    d = data["dir"]
    p = CountedGenes.prepare(data["ref"], None, False, str(d / "w"))
    res, _, _ = counts(data, p)
    plain = "".join(
        gtf_line(f, l, r, "+", {"gene_id": "gP", "transcript_id": "tP", "TSS": "False",
                                "PolyA": "False", "splice_hash": "x",
                                "ref_splice_pattern": "True"}, source="LRAA")
        for f, l, r in [("transcript", 40001, 41500), ("exon", 40001, 40500), ("exon", 41001, 41500)]
    )
    for name, keep in (("a.gtf", {"C.1", "H.1"}), ("b.gtf", {"C.1", "H.2"})):
        with open(d / name, "wt") as ofh:
            ofh.write(plain)
            for m in res.models:
                if m.get_transcript_id() in keep:
                    ofh.write(m.to_GTF_format() + "\n")
    out = d / "merged.gtf"
    subprocess.run(
        [sys.executable, os.path.join(REPO, "util", "merge_LRAA_GTFs.py"), "--gtf",
         str(d / "a.gtf"), str(d / "b.gtf"), "--genome", data["fa"], "--output_gtf", str(out)],
        check=True, cwd=d, capture_output=True,
    )
    tx = [l for l in open(out) if "\ttranscript\t" in l and CountedGenes.TAG in l]
    ids = sorted(l.split('transcript_id "')[1].split('"')[0] for l in tx)
    assert ids == ["C.1", "H.1", "H.2"]
    assert sum("\texon\t" in l and 'transcript_id "H.1"' in l for l in open(out)) == 3
    track = list(csv.DictReader(open(str(out) + ".tracking.tsv"), delimiter="\t"))
    assert sum(r["merged_transcript_id"] == "C.1" for r in track) == 2


def test_rdna_sequence_follows_the_genome_build(caplog):
    caplog.set_level("INFO")
    assert RdnaMask.resolve_rdna_fasta(None).endswith("human-GRCh38/rDNA_unit.fa")
    LRAA_Globals.config["genome_build"] = "mouse-GRCm38"
    # both mouse builds share one unit (GRCm38's is a link to GRCm39's)
    assert RdnaMask.resolve_rdna_fasta(None).endswith("mouse-GRCm39/rDNA_unit.fa")
    LRAA_Globals.config["genome_build"] = "arabidopsis-TAIR10"
    assert RdnaMask.resolve_rdna_fasta(None).endswith("arabidopsis-TAIR10/rDNA_unit.fa")
    LRAA_Globals.config["genome_build"] = "none"
    assert RdnaMask.resolve_rdna_fasta(None) is None
    assert "bundles no rDNA unit" in caplog.text
    # an organism named by a caller (build_rdna_mask_bed.py --organism)
    assert RdnaMask.resolve_rdna_fasta(None, "zebrafish") is None
    assert "no rDNA sequence is bundled" in caplog.text
    assert RdnaMask.build_rdna_mask_bed("x.fa", None) is None
    human = RdnaMask.DEFAULT_RDNA_CASSETTE_FASTA
    assert RdnaMask.resolve_rdna_fasta(human) == os.path.realpath(human)


def test_standalone_chunk_pipeline_refuses_the_mode(tmp_path):
    import ChunkedRun

    cfg = tmp_path / "c.json"
    cfg.write_text(json.dumps({"count_only_immune_genes": True}))
    args = ChunkedRun.default_args(worker_config_json=str(cfg))
    with pytest.raises(ChunkedRun.PipelineError):
        ChunkedRun.refuse_standalone_counted_genes(args)


def test_concurrent_mask_writes_do_not_collide(tmp_path):
    """The two strands of a chunk write the same mask from two threads of one process."""
    from concurrent.futures import ThreadPoolExecutor

    spans = {("c", "+"): [(i * 10, i * 10 + 5) for i in range(2000)]}
    for i in range(40):
        stem = str(tmp_path / "m{}".format(i))
        with ThreadPoolExecutor(8) as pool:
            paths = set(pool.map(lambda _: CountedGenes.write_mask_bed(spans, stem), range(8)))
        assert len(paths) == 1
    assert not list(tmp_path.glob("*.tmp"))
