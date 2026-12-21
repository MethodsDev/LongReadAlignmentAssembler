"""A gene takes the symbol of the reference gene holding most of its reads."""

from gene_symbol_utils import parse_gffcompare_mappings, read_ig_tr_segment_kinds


def _tracking(tmp_path, records):
    path = tmp_path / "gffcmp.tracking"
    path.write_text(
        "".join(
            "TCONS_{0}\tXLOC_1\t{1}|{1}.t\t{2}\tq1:G|{3}|2|0|0|0|900\n".format(i, ref, code, tx)
            for i, (ref, code, tx) in enumerate(records)
        )
    )
    return str(path)


# an exact V-segment model with one read, and the constant-gene models with all the others
IGK = [("IGKV4-1", "=", "t1"), ("IGKC", "j", "t2"), ("IGKC", "k", "t3")]


def test_reads_decide_the_gene_symbol(tmp_path):
    counts = {"t1": 1.0, "t2": 300.0, "t3": 200.0}
    m = parse_gffcompare_mappings(_tracking(tmp_path, IGK), transcript_read_counts=counts)
    assert m["G"] == ("IGKC", "IGKC.t")
    # transcripts keep their own match
    assert m["t1"][0] == "IGKV4-1"
    assert m["t2"][0] == "IGKC"


def test_without_counts_the_class_code_decides(tmp_path):
    path = _tracking(tmp_path, IGK)
    assert parse_gffcompare_mappings(path)["G"][0] == "IGKV4-1"
    zero = {"t1": 0.0, "t2": 0.0, "t3": 0.0}
    assert parse_gffcompare_mappings(path, transcript_read_counts=zero)["G"][0] == "IGKV4-1"


def test_intronic_and_antisense_matches_never_outvote_exonic_ones(tmp_path):
    records = [("HOST", "i", "t1"), ("ANTI", "x", "t2"), ("GENE", "j", "t3")]
    m = parse_gffcompare_mappings(
        _tracking(tmp_path, records),
        transcript_read_counts={"t1": 900.0, "t2": 900.0, "t3": 5.0},
    )
    assert m["G"][0] == "GENE"


def test_ties_do_not_depend_on_file_order(tmp_path):
    records = [("B", "j", "t1"), ("A", "j", "t2")]
    counts = {"t1": 5.0, "t2": 5.0}
    for recs in (records, records[::-1]):
        m = parse_gffcompare_mappings(_tracking(tmp_path, recs), transcript_read_counts=counts)
        assert m["G"][0] == "A"


def test_a_constant_gene_names_the_gene_before_its_segments(tmp_path):
    """J spliced to C matches the J segment and can hold most reads."""

    gtf = tmp_path / "ref.gtf"
    gtf.write_text(
        'chr2\tr\tgene\t1\t9\t.\t-\t.\tgene_id "IGKJ1"; gene_type "IG_J_gene";\n'
        'chr2\tr\tgene\t1\t9\t.\t-\t.\tgene_id "IGKC"; gene_biotype "IG_C_gene";\n'
        'chr2\tr\tgene\t1\t9\t.\t-\t.\tgene_id "OTHER"; gene_type "protein_coding";\n'
    )
    kinds = read_ig_tr_segment_kinds(str(gtf))
    assert kinds == {"IGKJ1": "segment", "IGKC": "constant"}

    path = _tracking(tmp_path, [("IGKJ1", "j", "t1"), ("IGKC", "j", "t2")])
    m = parse_gffcompare_mappings(
        path, transcript_read_counts={"t1": 90.0, "t2": 10.0}, ig_tr_segment_kinds=kinds
    )
    assert m["G"][0] == "IGKC"
    assert m["t1"][0] == "IGKJ1"
    # without any reads on the constant gene, the segment is the right name
    m = parse_gffcompare_mappings(
        path, transcript_read_counts={"t1": 90.0}, ig_tr_segment_kinds=kinds
    )
    assert m["G"][0] == "IGKJ1"
