#!/usr/bin/env python3

import gzip
import subprocess
import sys
from pathlib import Path


def test_single_cell_symbol_mapping_uses_ranked_strand_aware_gffcompare_parser(
    tmp_path,
):
    script = Path(__file__).with_name("incorporate_gene_symbols_in_sc_features.py")
    ref_gtf = tmp_path / "reference.gtf"
    id_mappings = tmp_path / "id_mappings.tsv"
    tracking = tmp_path / "gffcmp.tracking"
    sparse_matrix_dir = tmp_path / "isoform-sparseM"
    sparse_matrix_dir.mkdir()

    ref_gtf.write_text(
        'chr1\tref\ttranscript\t1\t100\t.\t+\t.\tgene_id "REF_C"; transcript_id "REF_C_TX"; gene_name "GENE_C";\n'
        'chr1\tref\ttranscript\t1\t100\t.\t+\t.\tgene_id "REF_J"; transcript_id "REF_J_TX"; gene_name "GENE_J";\n'
        'chr1\tref\ttranscript\t1\t100\t.\t-\t.\tgene_id "REF_X"; transcript_id "REF_X_TX"; gene_name "GENE_X";\n'
    )
    id_mappings.write_text(
        "gene_id\ttranscript_id\ttranscript_splice_hash_code\n"
        "LRAA_GENE\tLRAA_TX\tLRAA_SPLICE\n"
        "LRAA_ANTI_GENE\tLRAA_ANTI_TX\tLRAA_ANTI_SPLICE\n"
    )
    tracking.write_text(
        "TCONS_1\tXLOC_1\tREF_C|REF_C_TX\tc\tq1:LRAA_GENE|LRAA_TX|1|1.0|1.0|1.0\n"
        "TCONS_2\tXLOC_2\tREF_J|REF_J_TX\tj\tq1:LRAA_GENE|LRAA_TX|1|1.0|1.0|1.0\n"
        "TCONS_3\tXLOC_3\tREF_X|REF_X_TX\tx\tq1:LRAA_ANTI_GENE|LRAA_ANTI_TX|1|1.0|1.0|1.0\n"
    )
    with gzip.open(sparse_matrix_dir / "features.tsv.gz", "wt") as features:
        features.write("LRAA_TX\nLRAA_ANTI_TX\n")

    result = subprocess.run(
        [
            sys.executable,
            str(script),
            "--ref_gtf",
            str(ref_gtf),
            "--id_mappings",
            str(id_mappings),
            "--sparseM_dirs",
            str(sparse_matrix_dir),
            "--gffcompare_tracking",
            str(tracking),
        ],
        check=False,
        capture_output=True,
        text=True,
    )

    assert result.returncode == 0, result.stderr
    with gzip.open(sparse_matrix_dir / "features.tsv.gz", "rt") as features:
        assert features.read().splitlines() == ["GENE_C^LRAA_TX", "LRAA_ANTI_TX"]


def test_precomposed_gene_feature_is_accepted_without_double_prefix(tmp_path):
    script = Path(__file__).with_name("incorporate_gene_symbols_in_sc_features.py")
    ref_gtf = tmp_path / "reference.gtf"
    id_mappings = tmp_path / "id_mappings.tsv"
    sparse_matrix_dir = tmp_path / "gene-sparseM"
    sparse_matrix_dir.mkdir()

    ref_gtf.write_text(
        "chrM\tref\ttranscript\t1\t100\t.\t+\t.\t"
        'gene_id "ENSG00000198888"; transcript_id "ENST00000361390"; '
        'gene_name "RENAMED-MT-ND1";\n'
    )
    id_mappings.write_text(
        "gene_id\ttranscript_id\ttranscript_splice_hash_code\tnum_exons\n"
        "MT-ND1^ENSG00000198888\tENST00000361390\tENST00000361390\t1\n"
    )
    with gzip.open(sparse_matrix_dir / "features.tsv.gz", "wt") as features:
        features.write("MT-ND1^ENSG00000198888\n")

    result = subprocess.run(
        [
            sys.executable,
            str(script),
            "--ref_gtf",
            str(ref_gtf),
            "--id_mappings",
            str(id_mappings),
            "--sparseM_dirs",
            str(sparse_matrix_dir),
        ],
        check=False,
        capture_output=True,
        text=True,
    )

    assert result.returncode == 0, result.stderr
    with gzip.open(sparse_matrix_dir / "features.tsv.gz", "rt") as features:
        assert features.read().splitlines() == ["MT-ND1^ENSG00000198888"]


def test_splice_hash_is_named_from_any_member_and_kept_when_unnamed(tmp_path):
    # Pattern HASH_AB has two isoforms; only the first one gffcompare places, and the
    # mapping file lists it first, so a lookup through the last row alone missed it.
    # HASH_NOVEL matches no reference gene: it must come out as its hash, not as its
    # transcript id.
    script = Path(__file__).with_name("incorporate_gene_symbols_in_sc_features.py")
    ref_gtf = tmp_path / "reference.gtf"
    id_mappings = tmp_path / "id_mappings.tsv"
    tracking = tmp_path / "gffcmp.tracking"
    sparse_matrix_dir = tmp_path / "splice_pattern-sparseM"
    sparse_matrix_dir.mkdir()

    ref_gtf.write_text(
        'chr1\tref\ttranscript\t1\t100\t.\t+\t.\tgene_id "REF_G"; transcript_id "REF_G_TX"; gene_name "GENE_G";\n'
    )
    id_mappings.write_text(
        "gene_id\ttranscript_id\ttranscript_splice_hash_code\tnum_exons\n"
        "g:chr1:+:comp-1\tt:chr1:+:comp-1:iso-1\tHASH_AB\t3\n"
        "g:chr1:+:comp-1\tt:chr1:+:comp-1:iso-2\tHASH_AB\t3\n"
        "g:chr1:+:comp-2\tt:chr1:+:comp-2:iso-1\tHASH_NOVEL\t2\n"
    )
    tracking.write_text(
        "TCONS_1\tXLOC_1\tREF_G|REF_G_TX\tj\tq1:g:chr1:+:comp-1|t:chr1:+:comp-1:iso-1|1|1.0|1.0|1.0\n"
    )
    with gzip.open(sparse_matrix_dir / "features.tsv.gz", "wt") as features:
        features.write("HASH_AB\nHASH_NOVEL\n")

    result = subprocess.run(
        [
            sys.executable,
            str(script),
            "--ref_gtf",
            str(ref_gtf),
            "--id_mappings",
            str(id_mappings),
            "--sparseM_dirs",
            str(sparse_matrix_dir),
            "--gffcompare_tracking",
            str(tracking),
        ],
        check=False,
        capture_output=True,
        text=True,
    )

    assert result.returncode == 0, result.stderr
    with gzip.open(sparse_matrix_dir / "features.tsv.gz", "rt") as features:
        assert features.read().splitlines() == ["GENE_G^HASH_AB", "HASH_NOVEL"]
    mapped = (tmp_path / "id_mappings.tsv.wAnnotIDs").read_text().splitlines()
    assert mapped[1].split("\t")[-1] == "GENE_G^HASH_AB"
    assert mapped[2].split("\t")[-1] == "GENE_G^HASH_AB"
    assert mapped[3].split("\t")[-1] == "HASH_NOVEL"


def test_quant_only_reference_gtf_with_attributes_between_ids(tmp_path):
    # quant_only names its features from the reference GTF it quantified against; in GENCODE /
    # 10x GTFs gene_version sits between gene_id and transcript_id, which once matched nothing.
    script = Path(__file__).with_name("incorporate_gene_symbols_in_sc_features.py")
    ref_gtf = tmp_path / "genes.gtf"
    id_mappings = tmp_path / "id_mappings.tsv"
    tracking = tmp_path / "gffcmp.tracking"
    sparse_matrix_dir = tmp_path / "isoform-sparseM"
    sparse_matrix_dir.mkdir()
    gene_matrix_dir = tmp_path / "gene-sparseM"
    gene_matrix_dir.mkdir()

    attrs = 'gene_id "ENSG01"; gene_version "5"; transcript_id "ENST01"; transcript_version "2"; gene_name "GENE_A";'
    ref_gtf.write_text(
        "#!genome-build GRCh38\n"
        'chr1\tref\tgene\t1\t100\t.\t+\t.\tgene_id "ENSG01"; gene_version "5"; gene_name "GENE_A";\n'
        f"chr1\tref\ttranscript\t1\t100\t.\t+\t.\t{attrs}\n"
        f"chr1\tref\texon\t1\t100\t.\t+\t.\t{attrs} exon_number \"1\";\n"
    )
    id_mappings.write_text(
        "gene_id\ttranscript_id\ttranscript_splice_hash_code\nENSG01\tENST01\tHASH_A\n"
    )
    tracking.write_text(
        "TCONS_1\tXLOC_1\tENSG01|ENST01\t=\tq1:ENSG01|ENST01|1|1.0|1.0|1.0\n"
    )
    with gzip.open(sparse_matrix_dir / "features.tsv.gz", "wt") as features:
        features.write("ENST01\n")
    with gzip.open(gene_matrix_dir / "features.tsv.gz", "wt") as features:
        features.write("ENSG01\n")

    result = subprocess.run(
        [
            sys.executable,
            str(script),
            "--ref_gtf",
            str(ref_gtf),
            "--id_mappings",
            str(id_mappings),
            "--sparseM_dirs",
            str(gene_matrix_dir),
            str(sparse_matrix_dir),
            "--gffcompare_tracking",
            str(tracking),
            "--LRAA_gtf",
            str(ref_gtf),
        ],
        check=False,
        capture_output=True,
        text=True,
    )

    assert result.returncode == 0, result.stderr
    with gzip.open(sparse_matrix_dir / "features.tsv.gz", "rt") as features:
        assert features.read().splitlines() == ["GENE_A^ENST01"]
    updated = (tmp_path / "genes.gtf.updated.gtf").read_text().splitlines()
    assert len(updated) == 3
    assert updated[0].endswith('gene_id "GENE_A^ENSG01"; gene_version "5"; gene_name "GENE_A";')
    assert 'gene_id "GENE_A^ENSG01"; gene_version "5";' in updated[1]
    assert 'transcript_id "GENE_A^ENST01"; transcript_version "2";' in updated[1]
    assert 'gene_version "5";' in updated[1]
    assert 'transcript_id "GENE_A^ENST01"' in updated[2]


def test_gene_symbol_follows_the_reads_of_the_isoform_matrix(tmp_path):
    script = Path(__file__).with_name("incorporate_gene_symbols_in_sc_features.py")
    ref_gtf = tmp_path / "reference.gtf"
    ref_gtf.write_text(
        "".join(
            'chr2\tref\ttranscript\t1\t100\t.\t-\t.\tgene_id "{0}"; transcript_id "{0}_TX"; gene_name "{1}";\n'.format(g, n)
            for g, n in (("REF_V", "IGKV4-1"), ("REF_C", "IGKC"))
        )
    )
    id_mappings = tmp_path / "id_mappings.tsv"
    id_mappings.write_text(
        "gene_id\ttranscript_id\ttranscript_splice_hash_code\nG\tT1\tS1\nG\tT2\tS2\n"
    )
    tracking = tmp_path / "gffcmp.tracking"
    tracking.write_text(
        "TCONS_1\tXLOC_1\tREF_V|REF_V_TX\t=\tq1:G|T1|1|1.0|1.0|1.0\n"
        "TCONS_2\tXLOC_1\tREF_C|REF_C_TX\tj\tq1:G|T2|1|1.0|1.0|1.0\n"
    )
    matrices = {
        "gene": (["G"], [(1, 1, 60), (1, 2, 41)]),
        "isoform": (["T1", "T2"], [(1, 1, 1), (2, 1, 59), (2, 2, 41)]),
    }
    dirs = []
    for level, (features, entries) in matrices.items():
        d = tmp_path / level
        d.mkdir()
        dirs.append(str(d))
        with gzip.open(d / "features.tsv.gz", "wt") as fh:
            fh.write("\n".join(features) + "\n")
        with gzip.open(d / "matrix.mtx.gz", "wt") as fh:
            fh.write("%%MatrixMarket matrix coordinate real general\n")
            fh.write("{} 2 {}\n".format(len(features), len(entries)))
            fh.writelines("{} {} {}\n".format(*e) for e in entries)

    result = subprocess.run(
        [sys.executable, str(script), "--ref_gtf", str(ref_gtf), "--id_mappings", str(id_mappings),
         "--gffcompare_tracking", str(tracking), "--sparseM_dirs"] + dirs,
        capture_output=True,
        text=True,
    )
    assert result.returncode == 0, result.stderr
    names = {}
    for level, d in zip(matrices, dirs):
        with gzip.open(Path(d) / "features.tsv.gz", "rt") as fh:
            names[level] = fh.read().split()
    assert names == {"gene": ["IGKC^G"], "isoform": ["IGKV4-1^T1", "IGKC^T2"]}
