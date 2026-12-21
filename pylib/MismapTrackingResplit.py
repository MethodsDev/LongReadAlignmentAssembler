#!/usr/bin/env python3
# encoding: utf-8

"""Bring the read tracking (and quant.expr) in line with the alignment-mismapping filter.

The whole-genome mismapping filter (AlignmentMismappingFilter) removes isoforms from the
merged gtf and quant.expr. The read tracking, and everything built from it (the
single-cell matrices, the gene-body sidecar), would otherwise keep rows for those
isoforms. This module corrects the tracking so all of them agree:

  1. every tracking row of a removed isoform is dropped;
  2. a read that also had rows on surviving isoforms ("re-split") keeps its total: its
     surviving fractions are rescaled so they sum to what all its rows summed to before.
     If the survivors held zero mass (EM gave the removed isoform all of the read), the
     read's total is split equally over the survivors instead, since a proportional
     rescale is undefined; those reads are counted separately;
  3. a read whose rows were ALL on removed isoforms becomes unassigned: no rows;
  4. is_unique is recomputed for every re-split read (one surviving row -> unique).

A "read" here is one (mp_id, read_name) pair, which is exactly the unit both quant
writers use for one read's set of rows: the streaming writer emits one read's rows per
path (StreamingQuant.stream_assign) and the batch writer one row per (multipath,
isoform) for each read of that multipath (Quantify.report_quant_results). Its rows need
not be adjacent in the file (the batch writer loops over isoforms), so the correction
takes two passes: pass 1 finds the reads that touch a removed isoform (and sums
frac_assigned per isoform, an annotation-sized table); pass 2 copies every other line
through verbatim and holds only the affected reads' rows, which are rewritten at the
END of the file. Nothing downstream depends on row order (the sparse-matrix builders and
the cluster splitter aggregate), so moving those rows is harmless.

quant.expr is then recomputed for the affected genes the way the default (streaming)
quant writer derives it from the tracking (StreamingQuant.StreamingTotals.record and
write_expr), and TPM the way the genome-wide merge does (_merge_quant_expr_files):

  all_reads                  sum of frac_assigned over the isoform's rows (read_weight is
                             NOT multiplied in: it is the 3'-agreement weight, already
                             folded into frac_assigned by the E-step)
  uniq_reads                 rows with is_unique = 1
  uniq_FSM_reads             rows with is_unique = 1 and is_FSM = 1
  has_FSM_read               any row with is_FSM = 1 (unchanged: a surviving isoform keeps
                             all its own rows)
  isoform_fraction           all_reads / sum of all_reads over the gene's isoforms (the
                             quant gene_id column, unrounded sums)
  unique_gene_read_fraction  uniq_reads / the same gene sum
  TPM                        all_reads / sum of all_reads over the whole file * 1e6
  RPM_total_reads            all_reads / num_total_reads * 1e6

Only stdlib is imported, so the per-shard single-cell task (lraa-sc image) can run it.
"""

import csv
import gzip
import io
import logging
import os
import shutil
import subprocess
from collections import defaultdict

logger = logging.getLogger(__name__)

TRACKING_REQUIRED_COLUMNS = (
    "gene_id",
    "transcript_id",
    "mp_id",
    "read_name",
    "frac_assigned",
    "is_unique",
    "is_FSM",
)

# A tracking sum within printing precision of quant.expr's all_reads (printed with one
# decimal, plus the 6-decimal rounding of each frac_assigned summed over the isoform's
# rows) is the same number: the default quant writer derives all_reads from exactly
# these rows. Beyond that, quant.expr came from a writer that does not sum the tracking
# (--no_stream_reads with coverage normalization weights each multipath by its read
# weight, while the tracking lists only the reads that survived thinning), and the
# correction is applied as a delta on the printed value instead.
_ALL_READS_PRINT_TOL = 0.05 + 1e-6
_FRAC_PRINT_TOL = 5e-7


# ---------------------------------------------------------------------------
# file helpers
# ---------------------------------------------------------------------------
def is_gzipped(path):
    with open(path, "rb") as fh:
        return fh.read(2) == b"\x1f\x8b"


def open_text_in(path):
    """Plain or gzipped text, decided by the file's magic bytes, not its name."""
    if is_gzipped(path):
        return gzip.open(path, "rt", newline="")
    return open(path, "rt", newline="")


class _TextOut:
    """Text writer, plain or gzip. Gzip goes through `pigz -n` when available (fast,
    and -n keeps no name/mtime so the bytes are reproducible), else gzip with mtime=0."""

    def __init__(self, path, gz):
        self._path = path
        self._proc = None
        self._raw = None
        if not gz:
            self._fh = open(path, "wt", newline="")
            return
        pigz = shutil.which("pigz")
        if pigz:
            self._raw = open(path, "wb")
            self._proc = subprocess.Popen(
                [pigz, "-n", "-c"], stdin=subprocess.PIPE, stdout=self._raw
            )
            self._fh = io.TextIOWrapper(self._proc.stdin, encoding="utf-8", newline="")
        else:
            self._raw = open(path, "wb")
            gzf = gzip.GzipFile(fileobj=self._raw, mode="wb", mtime=0, compresslevel=6)
            self._fh = io.TextIOWrapper(gzf, encoding="utf-8", newline="")

    def write(self, s):
        return self._fh.write(s)

    def close(self):
        self._fh.close()
        if self._proc is not None:
            rc = self._proc.wait()
            self._raw.close()
            if rc != 0:
                raise RuntimeError(f"pigz exited {rc} writing {self._path}")
        elif self._raw is not None:
            self._raw.close()

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc, tb):
        self.close()
        return False


def read_drop_set_from_filter_log(log_path):
    """transcript_ids removed by the mismapping filter, from its log (first column)."""
    drop = set()
    with open(log_path, "rt") as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            tid = line.split("\t", 1)[0].strip()
            if tid == "transcript_id":
                continue
            drop.add(tid)
    return drop


# ---------------------------------------------------------------------------
# tracking re-split
# ---------------------------------------------------------------------------
class ResplitResult:
    """What the tracking correction did, plus the per-isoform totals quant needs."""

    def __init__(self, n_removed_isoforms):
        self.n_removed_isoforms = n_removed_isoforms
        self.rows_in = 0
        self.rows_out = 0
        self.rows_removed = 0
        self.reads_affected = 0
        self.reads_resplit = 0
        self.reads_unassigned = 0
        # re-split reads whose survivors held zero mass: split equally instead
        self.reads_resplit_equal = 0
        # sum of frac_assigned per transcript over the INPUT tracking (all transcripts)
        self.old_frac_sum = defaultdict(float)
        self.old_row_count = defaultdict(int)
        # per transcript: (new - old) sum of frac_assigned, and gained unique / unique-FSM
        # rows. Only transcripts touched by an affected read appear.
        self.delta_frac = defaultdict(float)
        self.uniq_gain = defaultdict(int)
        self.uniq_fsm_gain = defaultdict(int)
        # transcript -> gene_id (tracking's gene_id column) for every touched transcript
        self.tid_gene = {}
        # removed transcripts that had at least one tracking row
        self.dropped_tids_seen = set()
        # read_name -> {gene_id: old frac sum} / {gene_id: new frac sum}, for the
        # gene-body sidecar. Affected reads only.
        self.read_gene_old = {}
        self.read_gene_new = {}

    def changed_transcripts(self):
        return set(self.delta_frac) | set(self.uniq_gain) | set(self.uniq_fsm_gain)

    def summary_str(self):
        return (
            "tracking correction: {} removed isoforms, {} rows in, {} rows removed, {} reads "
            "re-split ({} split equally: survivors held no mass), {} reads made "
            "unassigned".format(
                self.n_removed_isoforms,
                self.rows_in,
                self.rows_removed,
                self.reads_resplit,
                self.reads_resplit_equal,
                self.reads_unassigned,
            )
        )


def _header_index(header_fields, path):
    idx = {name: i for i, name in enumerate(header_fields)}
    missing = [c for c in TRACKING_REQUIRED_COLUMNS if c not in idx]
    if missing:
        raise RuntimeError(
            "tracking file {} lacks required column(s) {}".format(path, ",".join(missing))
        )
    return idx


def _iter_tracking(fh, path, maxsplit_of=None):
    """Yield (kind, line, fields) with kind in {"pass", "header", "row"}.

    "pass" lines (leading/mid-file comments, blank lines) are copied verbatim.
    maxsplit_of(header_fields) -> maxsplit for data rows (-1: split fully); splitting
    only as far as the needed columns is most of the speed on ~100 M rows.
    """
    header = None
    maxsplit = -1
    for line in fh:
        if header is None:
            if line.startswith("#") or not line.strip():
                yield "pass", line, None
                continue
            header = line.rstrip("\r\n").split("\t")
            if maxsplit_of is not None:
                maxsplit = maxsplit_of(header)
            yield "header", line, header
            continue
        if line[0] == "#" or line == "\n" or not line.strip():
            yield "pass", line, None
            continue
        yield "row", line, line.rstrip("\r\n").split("\t", maxsplit)
    if header is None:
        raise RuntimeError(f"tracking file {path} has no header line")


def _maxsplit_for(columns):
    def f(header):
        idx = _header_index(header, "")
        return max(idx[c] for c in columns) + 1
    return f


def resplit_tracking(tracking_in, tracking_out, drop_set, sum_all_transcripts=True):
    """Write the corrected tracking to tracking_out (same compression as tracking_in).

    Returns a ResplitResult. tracking_out must differ from tracking_in.
    sum_all_transcripts: also sum frac_assigned per transcript over the whole input
    (needed to recompute quant.expr; not for a tracking-only correction).
    """
    drop_set = set(drop_set)
    result = ResplitResult(len(drop_set))
    gz = is_gzipped(tracking_in)

    # ---- pass 1: affected reads, and per-transcript frac sums
    affected = set()
    idx = None
    pass1_cols = ("transcript_id", "mp_id", "read_name", "gene_id")
    if sum_all_transcripts:
        pass1_cols += ("frac_assigned",)
    with open_text_in(tracking_in) as fh:
        for kind, line, f in _iter_tracking(fh, tracking_in, _maxsplit_for(pass1_cols)):
            if kind == "header":
                idx = _header_index(f, tracking_in)
                i_tid, i_frac = idx["transcript_id"], idx["frac_assigned"]
                i_mp, i_read, i_gene = idx["mp_id"], idx["read_name"], idx["gene_id"]
                continue
            if kind != "row":
                continue
            result.rows_in += 1
            tid = f[i_tid]
            if sum_all_transcripts:
                result.old_frac_sum[tid] += float(f[i_frac])
                result.old_row_count[tid] += 1
            if tid in drop_set:
                affected.add((f[i_mp], f[i_read]))
                result.dropped_tids_seen.add(tid)
                result.tid_gene[tid] = f[i_gene]

    result.reads_affected = len(affected)

    # ---- pass 2: copy through, holding the affected reads' rows
    held = {}  # key -> list of field lists, in first-seen order (dict order)
    i_uniq, i_fsm = idx["is_unique"], idx["is_FSM"]
    key_split = max(i_mp, i_read) + 1
    with open_text_in(tracking_in) as fh, _TextOut(tracking_out, gz) as ofh:
        for kind, line, _ in _iter_tracking(fh, tracking_in, lambda h: 0):
            if kind != "row":
                ofh.write(line)
                continue
            if affected:
                f = line.split("\t", key_split)
                key = (f[i_mp], f[i_read])
                if key in affected:
                    held.setdefault(key, []).append(line.rstrip("\r\n").split("\t"))
                    continue
            ofh.write(line)
            result.rows_out += 1

        for (mp_id, read_name), rows in held.items():
            survivors = [r for r in rows if r[i_tid] not in drop_set]
            old_total = sum(float(r[i_frac]) for r in rows)
            result.rows_removed += len(rows) - len(survivors)

            gene_old = result.read_gene_old.setdefault(read_name, defaultdict(float))
            gene_new = result.read_gene_new.setdefault(read_name, defaultdict(float))
            for r in rows:
                gene_old[r[i_gene]] += float(r[i_frac])
                result.tid_gene.setdefault(r[i_tid], r[i_gene])

            if not survivors:
                result.reads_unassigned += 1
                continue

            result.reads_resplit += 1
            surv_total = sum(float(r[i_frac]) for r in survivors)
            n = len(survivors)
            if surv_total > 0:
                scale = old_total / surv_total
                new_fracs = [float(r[i_frac]) * scale for r in survivors]
            elif old_total > 0:
                result.reads_resplit_equal += 1
                new_fracs = [old_total / n] * n
            else:
                new_fracs = [0.0] * n
            new_unique = "1" if n == 1 else "0"

            for r, nf in zip(survivors, new_fracs):
                tid = r[i_tid]
                old_f = float(r[i_frac])
                result.delta_frac[tid] += nf - old_f
                if new_unique == "1" and r[i_uniq] != "1":
                    result.uniq_gain[tid] += 1
                    if r[i_fsm] == "1":
                        result.uniq_fsm_gain[tid] += 1
                r = list(r)
                r[i_frac] = "{:.6f}".format(nf)
                r[i_uniq] = new_unique
                ofh.write("\t".join(r) + "\n")
                result.rows_out += 1
                gene_new[r[i_gene]] += nf

    return result


# ---------------------------------------------------------------------------
# quant.expr recompute
# ---------------------------------------------------------------------------
def _f(v, default=0.0):
    try:
        return float(v)
    except (TypeError, ValueError):
        return default


def recompute_quant_rows(fieldnames, rows, drop_set, result, num_total_reads=None):
    """Return (surviving rows, stats) with affected rows recomputed from the corrected
    tracking. `rows` are quant.expr dicts (with or without the dropped rows); dicts of
    survivors are modified in place.
    """
    drop_set = set(drop_set)
    stats = dict(
        rows_changed=0,
        genes_affected=0,
        tracking_inconsistent=0,
        dropped_expressed_without_rows=0,
    )

    # RPM_total_reads = all_reads * 1e6 / num_total_reads. num_total_reads is not in the
    # tracking or quant; when the caller does not know it, back-derive the constant from
    # the file itself (sum RPM / sum all_reads, over all input rows).
    def _base_count(r):
        """(unrounded count, whether it is the tracking sum)"""
        printed = _f(r.get("all_reads"))
        tid = r["transcript_id"]
        old_sum = result.old_frac_sum.get(tid, 0.0)
        tol = _ALL_READS_PRINT_TOL + _FRAC_PRINT_TOL * result.old_row_count.get(tid, 0)
        if abs(old_sum - printed) <= tol:
            return old_sum, True
        return printed, False

    has_rpm = "RPM_total_reads" in fieldnames
    rpm_per_read = None
    if has_rpm:
        if num_total_reads:
            rpm_per_read = 1e6 / float(num_total_reads)
        else:
            # over unrounded counts where the tracking gives them: the printed all_reads
            # (one decimal) is too coarse for a small library
            s_rpm = sum(_f(r.get("RPM_total_reads")) for r in rows)
            s_reads = sum(_base_count(r)[0] for r in rows)
            rpm_per_read = (s_rpm / s_reads) if s_reads > 0 else 0.0

    for r in rows:
        tid = r["transcript_id"]
        if tid in drop_set:
            result.tid_gene.setdefault(tid, r["gene_id"])
            if _f(r.get("all_reads")) > 0 and tid not in result.dropped_tids_seen:
                stats["dropped_expressed_without_rows"] += 1

    survivors = [r for r in rows if r["transcript_id"] not in drop_set]
    changed = result.changed_transcripts()

    # unrounded counts, before and after
    exact_new = {}
    for r in survivors:
        tid = r["transcript_id"]
        base, from_tracking = _base_count(r)
        if not from_tracking:
            stats["tracking_inconsistent"] += 1
        exact_new[tid] = (base, base + result.delta_frac.get(tid, 0.0))

    affected_genes = set()
    for tid in drop_set:
        g = result.tid_gene.get(tid)
        if g is not None:
            affected_genes.add(g)
    for r in survivors:
        if r["transcript_id"] in changed:
            affected_genes.add(r["gene_id"])
    stats["genes_affected"] = len(affected_genes)

    gene_total = defaultdict(float)
    for r in survivors:
        if r["gene_id"] in affected_genes:
            gene_total[r["gene_id"]] += exact_new[r["transcript_id"]][1]

    has_iso = "isoform_fraction" in fieldnames
    has_ugf = "unique_gene_read_fraction" in fieldnames
    has_ufsm = "uniq_FSM_reads" in fieldnames

    for r in survivors:
        tid = r["transcript_id"]
        if tid in changed:
            stats["rows_changed"] += 1
            old_c, new_c = exact_new[tid]
            r["all_reads"] = f"{new_c:.1f}"
            if "uniq_reads" in fieldnames:
                r["uniq_reads"] = str(int(_f(r["uniq_reads"])) + result.uniq_gain.get(tid, 0))
            if has_ufsm:
                r["uniq_FSM_reads"] = str(
                    int(_f(r["uniq_FSM_reads"])) + result.uniq_fsm_gain.get(tid, 0)
                )
            if has_rpm:
                r["RPM_total_reads"] = (
                    f"{_f(r['RPM_total_reads']) + (new_c - old_c) * rpm_per_read:.3f}"
                )
        g = r["gene_id"]
        if g in affected_genes:
            gt = gene_total[g]
            c = exact_new[tid][1]
            uniq = _f(r.get("uniq_reads"))
            if has_iso:
                r["isoform_fraction"] = f"{(c / gt if gt > 0 else 0.0):.3f}"
            if has_ugf:
                r["unique_gene_read_fraction"] = f"{(uniq / gt if gt > 0 else 0.0):0.3f}"

    # TPM over the whole file, as the genome-wide merge computes it (from the printed
    # all_reads values).
    if "TPM" in fieldnames:
        total = sum(_f(r.get("all_reads")) for r in survivors)
        for r in survivors:
            tpm = _f(r.get("all_reads")) / total * 1e6 if total > 0 else 0.0
            r["TPM"] = f"{tpm:.3f}"

    return survivors, stats


def _leading_comments_and_rows(quant_path):
    comments = []
    with open(quant_path, "rt", newline="") as fh:
        lines = fh.readlines()
    i = 0
    while i < len(lines) and lines[i].startswith("#"):
        comments.append(lines[i].rstrip("\r\n"))
        i += 1
    reader = csv.DictReader(lines[i:], delimiter="\t")
    return comments, reader.fieldnames, list(reader)


def write_quant(comments, fieldnames, rows, quant_out):
    with open(quant_out, "wt", newline="") as ofh:
        for c in comments:
            ofh.write(c + "\n")
        writer = csv.DictWriter(
            ofh, fieldnames=fieldnames, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        for r in rows:
            writer.writerow(r)


def recompute_quant_file(quant_in, quant_out, drop_set, result, num_total_reads=None):
    comments, fieldnames, rows = _leading_comments_and_rows(quant_in)
    survivors, stats = recompute_quant_rows(
        fieldnames, rows, drop_set, result, num_total_reads=num_total_reads
    )
    write_quant(comments, fieldnames, survivors, quant_out)
    return stats


# ---------------------------------------------------------------------------
# gene-body sidecar
# ---------------------------------------------------------------------------
def genes_fully_removed(gene_of_transcript, drop_set):
    """Genes every one of whose isoforms is in drop_set.

    gene_of_transcript: {transcript_id: gene_id} over ALL models of the filtered GTF (a
    gene keeps its gene-body rows while any model of it survives, reads or not).
    """
    drop_set = set(drop_set)
    survives = defaultdict(bool)
    for tid, gene in gene_of_transcript.items():
        survives[gene] |= tid not in drop_set
    return {g for g, alive in survives.items() if not alive}


def correct_gene_body_tracking(gb_in, gb_out, result, removed_genes=None):
    """Apply the re-split to the gene-body sidecar.

    source=isoform rows are per-(read, gene) sums of the read's tracking rows
    (GeneBodyRecorder.record_isoform), so for an affected read each gene's frac moves by
    the change in that gene's tracking sum; a gene left with no surviving isoform row for
    the read loses its row, and n_genes is reduced to match. A read made unassigned loses
    all its isoform rows. It is NOT re-placed by the gene-body rules: that needs the
    alignment, which is not here.

    removed_genes: genes the filter removed ALL isoforms of (genes_fully_removed). Their
    rows of every other source (gene_body:*, the intronic / unassigned placements) are
    dropped too, so such a gene is in no gene-body (gene_full, spliced, unspliced,
    ambiguous) matrix, consistent with the isoform outputs. A read that had such rows on
    other genes as well keeps its total there (rescaled, n_genes reduced); a read whose
    every such row was on removed genes loses them. These rows are written after the
    others, as the tracking re-split does with its rows.

    Rows of other sources otherwise, comments, the header and the #strand_check lines
    pass through verbatim. Returns a stats dict.
    """
    stats = dict(
        rows_in=0, rows_changed=0, rows_removed=0,
        gene_body_rows_removed=0, gene_body_rows_rescaled=0, gene_body_reads_unassigned=0,
        genes_removed=len(removed_genes or ()),
    )
    removed_genes = set(removed_genes or ())
    gz = is_gzipped(gb_in)
    rg_old, rg_new = result.read_gene_old, result.read_gene_new

    # genes dropped per read (for n_genes)
    dropped_genes = {}
    for read, old in rg_old.items():
        new = rg_new.get(read, {})
        dropped_genes[read] = {g for g in old if g not in new}

    def _columns(header):
        idx = {n: i for i, n in enumerate(header)}
        for c in ("gene_id", "read_name", "frac_assigned", "source", "n_genes"):
            if c not in idx:
                raise RuntimeError(f"gene-body tracking {gb_in} lacks column {c}")
        return idx

    # pass 1 (only with removed genes): reads with a non-isoform row on one of them
    affected = set()
    if removed_genes:
        header = None
        with open_text_in(gb_in) as fh:
            for line in fh:
                if line.startswith("#") or not line.strip():
                    continue
                f = line.rstrip("\r\n").split("\t")
                if header is None:
                    header = f
                    idx = _columns(header)
                    continue
                if f[idx["source"]] != "isoform" and f[idx["gene_id"]] in removed_genes:
                    affected.add(f[idx["read_name"]])

    held = {}
    header = None
    with open_text_in(gb_in) as fh, _TextOut(gb_out, gz) as ofh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                ofh.write(line)
                continue
            if header is None:
                header = line.rstrip("\r\n").split("\t")
                idx = _columns(header)
                i_g, i_r, i_f = idx["gene_id"], idx["read_name"], idx["frac_assigned"]
                i_s, i_n = idx["source"], idx["n_genes"]
                ofh.write(line)
                continue
            stats["rows_in"] += 1
            f = line.rstrip("\r\n").split("\t")
            read = f[i_r]
            if f[i_s] != "isoform":
                if read in affected:
                    held.setdefault(read, []).append(f)
                    continue
                ofh.write(line)
                continue
            if read not in rg_old or f[i_g] not in rg_old[read]:
                ofh.write(line)
                continue
            gene = f[i_g]
            if gene in dropped_genes[read]:
                stats["rows_removed"] += 1
                continue
            new_frac = float(f[i_f]) - rg_old[read][gene] + rg_new[read].get(gene, 0.0)
            f[i_f] = "{:.6f}".format(max(new_frac, 0.0))
            try:
                f[i_n] = str(max(int(f[i_n]) - len(dropped_genes[read]), 1))
            except ValueError:
                pass
            stats["rows_changed"] += 1
            ofh.write("\t".join(f) + "\n")

        for read, rows in held.items():
            # one read can carry rows of more than one source (rare); each source is
            # one placement of the read and is rescaled on its own
            by_source = defaultdict(list)
            for f in rows:
                by_source[f[i_s]].append(f)
            for _src, src_rows in by_source.items():
                keep = [f for f in src_rows if f[i_g] not in removed_genes]
                stats["gene_body_rows_removed"] += len(src_rows) - len(keep)
                if not keep:
                    stats["gene_body_reads_unassigned"] += 1
                    continue
                old_total = sum(float(f[i_f]) for f in src_rows)
                keep_total = sum(float(f[i_f]) for f in keep)
                scale = old_total / keep_total if keep_total > 0 else 1.0
                for f in keep:
                    f = list(f)
                    f[i_f] = "{:.6f}".format(float(f[i_f]) * scale)
                    f[i_n] = str(len(keep))
                    stats["gene_body_rows_rescaled"] += 1
                    ofh.write("\t".join(f) + "\n")
    return stats


# ---------------------------------------------------------------------------
# one call for all of it, writing temps; the caller renames
# ---------------------------------------------------------------------------
def tmp_path_for(path):
    return path + ".mismap_resplit.tmp"


def apply_to_outputs(
    drop_set,
    tracking_in,
    tracking_out,
    quant_in=None,
    quant_out=None,
    gene_body_in=None,
    gene_body_out=None,
    num_total_reads=None,
    removed_genes=None,
):
    """Correct tracking (and optionally quant.expr and the gene-body sidecar).

    Writes only to the *_out paths given; renaming them into place is the caller's job,
    so a failure part-way leaves every original intact. Returns (ResplitResult, stats).
    """
    result = resplit_tracking(tracking_in, tracking_out, drop_set)
    stats = {}
    if quant_in and quant_out:
        stats["quant"] = recompute_quant_file(
            quant_in, quant_out, drop_set, result, num_total_reads=num_total_reads
        )
        if stats["quant"]["dropped_expressed_without_rows"]:
            logger.warning(
                "%d removed isoform(s) have all_reads > 0 in quant.expr but no rows in "
                "the tracking file %s: the tracking may not be from the same run, or its "
                "transcript ids are namespaced differently",
                stats["quant"]["dropped_expressed_without_rows"],
                tracking_in,
            )
    if gene_body_in and gene_body_out:
        stats["gene_body"] = correct_gene_body_tracking(
            gene_body_in, gene_body_out, result, removed_genes=removed_genes
        )
    return result, stats


def log_summary(result, stats, label=""):
    msg = result.summary_str()
    q = stats.get("quant")
    if q:
        msg += "; quant.expr: {} isoform rows recomputed over {} genes".format(
            q["rows_changed"], q["genes_affected"]
        )
        if q["tracking_inconsistent"]:
            msg += (
                " ({} rows whose all_reads is not the tracking sum -- not the streaming "
                "quant writer -- were corrected as a delta on the printed value)".format(
                    q["tracking_inconsistent"]
                )
            )
    gb = stats.get("gene_body")
    if gb:
        msg += "; gene-body sidecar: {} rows changed, {} rows removed".format(
            gb["rows_changed"], gb["rows_removed"]
        )
        if gb.get("genes_removed"):
            msg += (
                "; {} gene(s) lost every isoform: {} of their gene-body rows removed, {} "
                "rows of the same reads on other genes rescaled, {} reads left with no "
                "gene-body row".format(
                    gb["genes_removed"], gb["gene_body_rows_removed"],
                    gb["gene_body_rows_rescaled"], gb["gene_body_reads_unassigned"],
                )
            )
    logger.info(
        "alignment-mismapping filter%s: %s",
        (" [" + label + "]") if label else "",
        msg,
    )
    return msg
