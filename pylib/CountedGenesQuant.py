#!/usr/bin/env python3
"""Counting step of the count-only genes (see CountedGenes for the whole design).

Each masked read goes to one gene and one annotated transcript of it:

  gene        the one with the most exonic overlap, a constant gene (IG/TR C gene) with
              enough overlap going before any V, D or J segment: a rearranged read covers
              a V, a J and a C gene, and the C gene names the chain.
  transcript  the most exonic overlap; among models within OVERLAP_SLACK_BP of it the one
              agreeing best with the read's introns; then a stable hash of the read name.

There is no EM, no percent-identity floor and no intron limit. Reads without enough
exonic overlap (mostly intronic, pre-mRNA) are not put on a transcript; with gene_body_counts
they get a gene-body row like any other unassigned read.
"""

import csv
import gzip
import hashlib
import logging
import os
from collections import defaultdict

import intervaltree
import pysam

import CountedGenes
import GeneBodyAssigner
import LRAA_Globals
import ReferenceSupport
import Util_funcs
from Pretty_alignment import Pretty_alignment
from Transcript import GTF_contig_to_transcripts, Transcript

logger = logging.getLogger(__name__)

# Transcripts this close to the best exonic overlap are told apart by their introns:
# a few bases at a read's ends should not outvote a junction.
OVERLAP_SLACK_BP = 10

MP_ID_PREFIX = "counted"


def _overlap(a, b):
    """bp shared by two sorted lists of inclusive intervals."""
    total = i = j = 0
    while i < len(a) and j < len(b):
        lend, rend = max(a[i][0], b[j][0]), min(a[i][1], b[j][1])
        if lend <= rend:
            total += rend - lend + 1
        if a[i][1] < b[j][1]:
            i += 1
        else:
            j += 1
    return total


def _stable_pick(read_name, ids):
    if len(ids) == 1:
        return ids[0]
    ids = sorted(ids)
    digest = hashlib.md5(str(read_name).encode("utf-8")).digest()
    return ids[int.from_bytes(digest[:8], "big") % len(ids)]


def load_models(gtf_path, gene_kinds):
    """Count-only models as fresh Transcript objects carrying only what LRAA writes."""
    models = []
    parsed = GTF_contig_to_transcripts.parse_GTF_to_Transcripts(gtf_path)
    for contig, transcripts in parsed.items():
        for t in transcripts:
            gid = t.get_gene_id()
            strand = t.get_strand()
            meta = t.get_meta() if hasattr(t, "get_meta") else t._meta
            kind = (
                (meta or {}).get(CountedGenes.TAG)
                or gene_kinds.get((gid, contig, strand))
                or gene_kinds.get((gid.split("^")[-1], contig, strand))
                or "user"
            )
            m = Transcript(contig, [list(x) for x in t.get_exon_segments()], strand)
            m.set_gene_id(gid)
            m.set_transcript_id(t.get_transcript_id())
            keep = {CountedGenes.TAG: kind}
            for key in ("gene_name", "gene_type", "gene_biotype"):
                if (meta or {}).get(key):
                    keep[key] = meta[key]
            m.add_meta(keep)
            m._imported_has_TSS = False
            m._imported_has_POLYA = False
            m._guide_class = "reference_annotation"
            models.append(m)
    ReferenceSupport.record_carried_model_identity(models)
    return models


class _Unit:
    """The models of one contig-strand, indexed for assignment."""

    def __init__(self, models):
        self.models = {}
        self.by_gene = defaultdict(list)
        self.kind = {}
        exons = defaultdict(list)
        for m in models:
            tid = m.get_transcript_id()
            segs = sorted(tuple(x) for x in m.get_exon_segments())
            chain = Util_funcs.intron_chain_from_segments(segs)
            self.models[tid] = (m, segs, chain, frozenset(chain))
            gid = m.get_output_gene_id()
            self.by_gene[gid].append(tid)
            self.kind[gid] = m._meta[CountedGenes.TAG]
            exons[gid].extend((s - 1, e) for s, e in segs)
        self.tree = intervaltree.IntervalTree()
        for gid, spans in exons.items():
            for s, e in CountedGenes._merge(spans):
                self.tree[s:e] = gid

    def exonic_by_gene(self, segs):
        ov = defaultdict(int)
        for lend, rend in segs:
            for iv in self.tree[lend - 1 : rend]:
                ov[iv.data] += min(rend, iv.end) - max(lend - 1, iv.begin)
        return ov

    def pick_gene(self, read_name, ov, min_bp):
        constant = {
            g: n for g, n in ov.items() if self.kind[g] == "constant" and n >= min_bp
        }
        pool = constant or ov
        best = max(pool.values())
        return _stable_pick(read_name, [g for g, n in pool.items() if n == best])

    def pick_transcript(self, read_name, gene_id, segs, allowed=None):
        """(transcript id, sole candidate?, full splice match?)"""
        tids = self.by_gene[gene_id]
        if allowed is not None:
            tids = [t for t in tids if t in allowed]
        chain = Util_funcs.intron_chain_from_segments(segs)
        introns = set(chain)
        scored = [(_overlap(segs, self.models[t][1]), t) for t in tids]
        best = max(n for n, _ in scored)
        ranked = []
        for n, t in scored:
            if n < best - OVERLAP_SLACK_BP:
                continue
            _m, _s, t_chain, t_introns = self.models[t]
            fsm = bool(chain) and chain == t_chain
            ranked.append(((fsm, len(introns & t_introns), n), t))
        top = max(k for k, _ in ranked)
        winners = [t for k, t in ranked if k == top]
        tid = _stable_pick(read_name, winners)
        return tid, len(winners) == 1, top[0]


def _iter_masked_reads(bam, contig, strand, spans, mask, min_mapq):
    """Each read the mask removed from this contig-strand, once."""
    prev_end = 0
    for start, end in spans:
        for read in bam.fetch(contig, start, end):
            # a read reaching back into the previous span was handed out there
            if read.reference_start < prev_end:
                continue
            if Util_funcs.alignment_class_discard_reason(read, strand, min_mapq):
                continue
            if CountedGenes.read_is_masked(read, strand, mask):
                yield read
        prev_end = end


class Result:
    def __init__(self):
        self.models = []            # reported Transcript objects
        self.quant_rows = []        # dicts, quant.expr columns
        self.stats = {}             # (contig, strand) -> counters
        self.transcript_ids = set()


def count(
    prepared, bam_path, genome_fasta, num_total_reads, track_fh, gene_body_fh=None,
    scope=None, min_isoform_fraction=0.0,
):
    """Count every masked read; write tracking (and gene-body) rows to the open handles.

    ``scope`` is (contigs or None, strand or None, region (lend, rend) or None), the
    run's own --contig/--region restriction. ``min_isoform_fraction`` applies to models
    reported for their reads (discovery): weaker ones are dropped and their reads go to
    the gene's remaining models.
    """
    cfg = LRAA_Globals.config
    min_mapq = int(cfg["min_mapping_quality_for_final_quant"])
    min_bp = int(cfg["counted_genes_min_overlap_bp"])
    min_frac = float(cfg["counted_genes_min_exonic_frac"])
    contigs, only_strand, region = scope or (None, None, None)
    mask = CountedGenes.load_mask_bed(prepared.mask_bed)

    units = defaultdict(list)
    for m in load_models(prepared.counted_gtf, prepared.gene_kinds):
        units[(m.get_contig_acc(), m.get_strand())].append(m)

    result = Result()
    with pysam.AlignmentFile(bam_path, "rb") as bam, pysam.FastaFile(genome_fasta) as fa:
        for key in sorted(set(mask or {}) | set(units)):
            contig, strand = key
            if contigs is not None and contig not in contigs:
                continue
            if only_strand and strand != only_strand:
                continue
            models = units.get(key, [])
            if region is not None:
                models = [
                    m for m in models
                    if m.get_coords()[0] >= region[0] and m.get_coords()[1] <= region[1]
                ]
            if not models and key not in (mask or {}):
                continue
            unit = _Unit(models)
            spans = list(zip(*mask[key])) if key in mask else []
            if region is not None:
                # clipped to the region rather than dropped when they cross its edge:
                # a gene span can cross it, and the run masks its reads in the region
                spans = [
                    (max(s, region[0] - 1), min(e, region[1]))
                    for s, e in spans
                    if s < region[1] and e > region[0] - 1
                ]
            readable = contig in bam.references and contig in fa.references and spans
            if readable:
                # transcribed_strand checks a flipped `ts` tag against the sequence
                Util_funcs.register_contig_seq_for_strand_check(contig, fa.fetch(contig))

            def assign(allowed, recorder=None, out=None):
                stats = defaultdict(int)
                counts, uniq, uniq_fsm, fsm_any = (defaultdict(int) for _ in range(4))
                if not readable:
                    return stats, counts, uniq, uniq_fsm, fsm_any
                for read in _iter_masked_reads(bam, contig, strand, spans, mask, min_mapq):
                    stats["reads"] += 1
                    name = Util_funcs.get_read_name_include_sc_encoding(read)
                    segs = sorted(
                        tuple(x)
                        for x in Pretty_alignment.read_to_pretty_alignment_segments(read)
                    )
                    aligned = sum(r - l + 1 for l, r in segs)
                    ov = unit.exonic_by_gene(segs)
                    exonic = min(aligned, sum(ov.values()))
                    # the mask's rule: enough exonic bases, or an exon (a short J/D
                    # segment) covered start to end
                    too_little = exonic < min_bp and not CountedGenes.read_covers_a_span(
                        read, strand, mask
                    )
                    if too_little or exonic < min_frac * aligned:
                        stats["not_exonic"] += 1
                        if recorder is not None:
                            recorder.record_unassigned(
                                name, segs, GeneBodyAssigner.introns_from_segments(segs),
                                "counted_gene_not_exonic",
                            )
                        continue
                    gid = unit.pick_gene(name, ov, min_bp)
                    tid, sole, fsm = unit.pick_transcript(
                        name, gid, segs, None if allowed is None else allowed[gid]
                    )
                    stats["assigned"] += 1
                    counts[tid] += 1
                    uniq[tid] += sole
                    uniq_fsm[tid] += sole and fsm
                    fsm_any[tid] += fsm
                    if out is None:
                        continue
                    n_exons = unit.models[tid][0].get_num_exon_segments()
                    row = (
                        gid, tid, _splice_hash(unit.models[tid][0]), n_exons,
                        "{}:{}".format(MP_ID_PREFIX, gid), 1.0,
                    )
                    out.write(
                        "{}\t{}\t{}\t{}\t{}\t{}\t1.000000\t1.000000\t{}\t{}\n".format(
                            *row[:5], name, int(sole), int(fsm)
                        )
                    )
                    if recorder is not None:
                        recorder.record_isoform(
                            name, segs, GeneBodyAssigner.introns_from_segments(segs), [row]
                        )
                return stats, counts, uniq, uniq_fsm, fsm_any

            allowed = None
            if not prepared.emit_zeros:
                _s, counts, _u, _uf, _f = assign(None)
                allowed = {}
                for gid, tids in unit.by_gene.items():
                    total = sum(counts[t] for t in tids)
                    if total:
                        top = max(counts[t] for t in tids)
                        allowed[gid] = {
                            t for t in tids
                            if counts[t] and (
                                counts[t] >= min_isoform_fraction * total or counts[t] == top
                            )
                        }

            recorder = None
            if gene_body_fh is not None and unit.models:
                recorder = GeneBodyAssigner.GeneBodyRecorder(
                    GeneBodyAssigner.GeneBodyIndex(models, strand),
                    gene_body_fh,
                    spill_dir=os.environ.get("LRAA_TMP_DIR"),
                    label="counted:{}{}".format(contig, strand),
                )
            stats, counts, uniq, uniq_fsm, fsm_any = assign(allowed, recorder, track_fh)
            if recorder is not None:
                recorder.finish()
            result.stats[key] = stats
            _quant_rows(
                unit, counts, uniq, uniq_fsm, fsm_any, prepared.emit_zeros,
                num_total_reads, result,
            )
    n = sum(s["reads"] for s in result.stats.values())
    a = sum(s["assigned"] for s in result.stats.values())
    logger.info(
        "count-only genes: %d read(s) masked from isoform analysis; %d counted on %d "
        "model(s), %d without enough exonic overlap%s",
        n, a, len(result.models), n - a,
        "" if gene_body_fh is None else " (offered to the gene-body counts)",
    )
    return result


def _splice_hash(m):
    if m.get_num_exon_segments() > 1:
        return Util_funcs.get_hash_code(m.get_introns_string())
    return m.get_transcript_id()


def _quant_rows(unit, counts, uniq, uniq_fsm, fsm_any, emit_zeros, num_total_reads, result):
    for gid in sorted(unit.by_gene):
        total = sum(counts[t] for t in unit.by_gene[gid])
        for tid in sorted(unit.by_gene[gid], key=lambda t: (-counts[t], t)):
            n = counts[tid]
            if not n and not emit_zeros:
                continue
            m = unit.models[tid][0]
            spliced = m.get_num_exon_segments() > 1
            result.quant_rows.append(
                {
                    "gene_id": gid,
                    "transcript_id": tid,
                    "uniq_reads": str(int(uniq[tid])),
                    "all_reads": "{:.1f}".format(n),
                    "isoform_fraction": "{:.3f}".format(n / total if total else 0.0),
                    "unique_gene_read_fraction": "{:.3f}".format(
                        uniq[tid] / total if total else 0.0
                    ),
                    "TPM": "0.000",  # set for every row once these are folded in
                    "exons": m.get_exons_string(),
                    "introns": m.get_introns_string() if spliced else "",
                    "splice_hash_code": _splice_hash(m),
                    "RPM_total_reads": "{:.3f}".format(
                        n / num_total_reads * 1e6 if num_total_reads else 0.0
                    ),
                    "uniq_FSM_reads": str(int(uniq_fsm[tid])),
                    "has_FSM_read": "1" if fsm_any[tid] else "0",
                }
            )
            result.models.append(m)
            result.transcript_ids.add(tid)


def append_to_quant_expr(quant_path, rows):
    """Add rows to a quant.expr and rescale TPM over all rows (all_reads / total * 1e6)."""
    comments, header, body = [], None, []
    with open(quant_path, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                comments.append(line)
            elif header is None:
                header = line.rstrip("\n").split("\t")
            else:
                body.append(line.rstrip("\n").split("\t"))
    unknown = set(rows[0]) - set(header) if rows else set()
    if unknown:
        raise RuntimeError(
            "quant.expr {} has no column(s) {}".format(quant_path, sorted(unknown))
        )
    body += [[r.get(c, "") for c in header] for r in rows]
    i_reads, i_tpm = header.index("all_reads"), header.index("TPM")
    total = sum(float(r[i_reads] or 0) for r in body)
    tmp = quant_path + ".counted.tmp"
    with open(tmp, "wt", newline="") as ofh:
        ofh.writelines(comments)
        writer = csv.writer(
            ofh, delimiter="\t", lineterminator="\n", quoting=csv.QUOTE_NONE,
            escapechar=None, quotechar=None,
        )
        writer.writerow(header)
        for r in body:
            r[i_tpm] = "{:.3f}".format(float(r[i_reads] or 0) / total * 1e6 if total else 0)
            writer.writerow(r)
    os.replace(tmp, quant_path)


def fold_in(
    prepared, bam_path, genome_fasta, num_total_reads, quant_path, tracking_path,
    gtf_path=None, gene_body_path=None, scope=None,
):
    """Count, then add the rows to a finished run's files. Returns the Result.

    Tracking and gene-body rows are appended as a further gzip member, which every
    reader of those files already handles.
    """
    def _append(path):
        return gzip.open(path, "at") if path.endswith(".gz") else open(path, "at")

    gb_fh = _append(gene_body_path) if gene_body_path else None
    try:
        with _append(tracking_path) as track_fh:
            result = count(
                prepared, bam_path, genome_fasta, num_total_reads, track_fh, gb_fh,
                scope=scope,
                min_isoform_fraction=float(LRAA_Globals.config["min_isoform_fraction"]),
            )
    finally:
        if gb_fh is not None:
            gb_fh.close()
    append_to_quant_expr(quant_path, result.quant_rows)
    if gtf_path:
        with open(gtf_path, "at") as ofh:
            for m in result.models:
                ofh.write(m.to_GTF_format() + "\n")
    return result
