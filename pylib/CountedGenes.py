#!/usr/bin/env python3
"""Count-only genes: immune loci that are masked from isoform analysis and counted apart.

Reads from rearranged immunoglobulin / T-cell-receptor genes and from the polymorphic
MHC genes do not resemble the reference the way other reads do: V(D)J junctions differ
in every cell and lie up to a megabase apart, and HLA alleles differ from the reference
by several percent. The percent-identity floor, the intron cap and the isoform model all
misread that, so those genes lose reads and collect false isoforms.

With config ``count_only_immune_genes`` on, and an annotation to recognize them in:

  prepare  the genes are taken out of the --gtf the run works with, and the spans to mask
           are written as a stranded BED (the mask): whole IG/TR loci (first to last
           segment; the pseudogenes and other genes inside are counted too) and MHC gene
           spans, per count_only_mask_method.
  mask     Util_funcs.quant_discard_reason drops every read with at least
           ``counted_genes_min_overlap_bp`` aligned bases in a span on its own strand,
           exactly where it drops rDNA reads, so no splice graph, EM or rescue sees them.
  count    CountedGenesQuant reads those regions from the full --bam, with no identity
           floor and no intron limit, and gives each read to one gene and one
           annotated transcript by exon overlap.
  fold in  the rows are added to the run's quant.expr, quant.tracking, GTF and
           gene-body outputs before anything is derived from them.

The mask and the counter call the one predicate below (``read_is_masked``), so a read is
handled by exactly one of the two paths. prepare, count and fold-in happen once, in the
top-level run; chunk workers only apply the mask, shifted to their chunk's coordinates.

This module holds recognition and the mask and must not import Util_funcs, which imports
it; the counting lives in CountedGenesQuant.
"""

import bisect
import gzip
import hashlib
import logging
import os
import uuid
import re
from collections import defaultdict

import LRAA_Globals

logger = logging.getLogger(__name__)

# Attribute an emitted count-only model carries in the GTF, so that a later run or
# merge_LRAA_GTFs given that GTF knows it without the annotation it came from.
TAG = "counted_gene"

# Kinds of count-only gene. "pseudogene" (an IG/TR pseudogene) and "embedded" (another
# gene inside an IG/TR locus span) are counted only when their locus is masked whole.
IG_TR_KINDS = ("constant", "segment", "pseudogene")


def _cfg(key):
    return LRAA_Globals.config[key]


def mhc_gene_names(species):
    return frozenset(_cfg("count_only_mhc_gene_names").get(species, ()))


# Kept for callers that use the old name.
MHC_GENES = {k: frozenset(v) for k, v in LRAA_Globals.config["count_only_mhc_gene_names"].items()}


def mask_method(gene_set_label):
    method = (_cfg("count_only_mask_method") or {}).get(gene_set_label, "gene_span")
    if method not in ("locus", "gene_span"):
        raise ValueError(
            "count_only_mask_method[{!r}] must be 'locus' or 'gene_span', not {!r}".format(
                gene_set_label, method
            )
        )
    return method


def ig_tr_locus(gene_name):
    """The IG/TR locus a gene name belongs to (count_only_ig_tr_loci), or None."""
    if not gene_name:
        return None
    for locus, pattern in _cfg("count_only_ig_tr_loci").items():
        if re.search(pattern, gene_name, re.IGNORECASE):
            return locus
    return None


def _ig_tr_kind(gene_name, biotype):
    """'constant', 'segment', 'pseudogene' for an IG/TR gene, else None.

    By type when the gene has one; by name (count_only_ig_tr_loci) only when it has no
    type attribute at all, as in annotations without gene_type / gene_biotype.
    """
    if biotype:
        if not re.search(_cfg("count_only_ig_tr_gene_type_regex"), biotype):
            return None
        if "pseudogene" in biotype:
            return "pseudogene"
        return "constant" if re.search(r"(^|_)C_(gene|region)$", biotype) else "segment"
    if ig_tr_locus(gene_name) is None:
        return None
    if re.search(_cfg("count_only_ig_tr_constant_name_regex"), gene_name, re.IGNORECASE):
        return "constant"
    return "segment"


def classify_gene(gene_id, gene_name, biotype, species, extra=frozenset()):
    """"constant", "segment", "pseudogene", "mhc", "user", or None for a gene that is not
    counted. "pseudogene" (IG/TR pseudogenes) only places and fills a whole-locus mask;
    recognize() drops it under gene-span masking."""
    kind = _ig_tr_kind(gene_name, biotype)
    if kind:
        return kind
    if gene_name in mhc_gene_names(species):
        return "mhc"
    if extra and (
        gene_name in extra or gene_id in extra or (gene_id or "").split(".")[0] in extra
    ):
        return "user"
    return None


def gene_set_label(kind):
    if kind in IG_TR_KINDS or kind == "embedded":
        return "ig_tr"
    return kind


# Stable-id prefixes that contradict a configured organism.
_GENE_ID_PREFIX = {"human": "ENSG0", "mouse": "ENSMUSG"}


def bundle_header(path):
    """{'organism', 'assembly', 'source', 'contig_lengths': {contig: length}} of a bundle."""
    info = {"contig_lengths": {}}
    with _open(path) as fh:
        for line in fh:
            if not line.startswith("#"):
                break
            f = line.rstrip("\n").split("\t")
            if f[0] == "#contig_length" and len(f) == 3:
                info["contig_lengths"][f[1]] = int(f[2])
            elif len(f) == 2:
                info[f[0].lstrip("#")] = f[1]
    return info


def bundled_genes_gtf(genome_lengths=None, work_dir=None):
    """The fallback annotation for a run with none: config count_only_genes_fallback_gtf,
    else the immune gene set bundled for config genome_build (GenomeBuild.immune_gtf).
    None when switched off (count_only_genes_builtin), when the build bundles none
    (arabidopsis-TAIR10, none), or when no contig of it is in the genome.

    The build's assembly is checked against ``genome_lengths``
    (GenomeBuild.check_genome; GenomeBuildMismatch on another assembly). Contig names are matched across naming styles (chr1 /
    1, chrM / MT): when the genome spells them differently from the bundle, a renamed
    copy is written to ``work_dir`` and returned.
    """
    import GenomeBuild

    if not LRAA_Globals.config.get("count_only_genes_builtin", True):
        return None
    path = LRAA_Globals.config.get("count_only_genes_fallback_gtf")
    if not path:
        build = GenomeBuild.name()
        path = GenomeBuild.immune_gtf(build)
        if path is not None and genome_lengths is not None:
            # LRAA checked this at startup; a direct caller gets the same guard
            GenomeBuild.check_genome(genome_lengths, build)
        if path is None:
            logger.warning(
                "count_only_immune_genes: the run has no annotation and genome_build %s "
                "bundles no immune gene set; nothing is masked. Give one in config "
                "count_only_genes_gtf or count_only_genes_fallback_gtf", build,
            )
            return None
    if genome_lengths is None:
        return path
    contigs = set()
    with _open(path) as fh:
        for line in fh:
            if not line.startswith("#"):
                contigs.add(line.split("\t", 1)[0])
    names = GenomeBuild.match_contigs(sorted(contigs), genome_lengths)
    if not names:
        logger.warning(
            "count_only_immune_genes: no contig of %s (%s) is in this genome; nothing is "
            "masked", path, ", ".join(sorted(contigs)),
        )
        return None
    if all(k == v for k, v in names.items()):
        return path
    os.makedirs(work_dir, exist_ok=True)
    token = hashlib.sha256(
        (os.path.realpath(path) + repr(sorted(names.items()))).encode()
    ).hexdigest()[:12]
    renamed = os.path.join(work_dir, "fallback_genes.{}.gtf".format(token))
    if not os.path.exists(renamed):
        tmp = renamed + "." + uuid.uuid4().hex
        with _open(path) as fh, open(tmp, "wt") as ofh:
            for line in fh:
                if line.startswith("#"):
                    continue
                c, rest = line.split("\t", 1)
                if c in names:
                    ofh.write(names[c] + "\t" + rest)
        os.replace(tmp, renamed)
    logger.info("count-only genes: %s with contigs renamed to the genome's: %s", path, renamed)
    return renamed


def enabled():
    return bool(LRAA_Globals.config.get("count_only_immune_genes", False))


def organism():
    # None under genome_build "none": no organism, so no MHC names
    return str(LRAA_Globals.config.get("organism") or "").strip().lower()


def _open(path, mode="rt"):
    return gzip.open(path, mode) if str(path).endswith(".gz") else open(path, mode)


def _attr(attributes, key):
    m = re.search(r'(?:^|[;\s]){} "([^"]*)"'.format(key), attributes)
    return m.group(1) if m else None


def extra_gene_names():
    """Names or gene ids from config ``count_only_gene_names`` (space/comma separated)."""
    raw = LRAA_Globals.config.get("count_only_gene_names") or ""
    if isinstance(raw, (list, tuple, set)):
        return {str(x) for x in raw}
    return {t for t in re.split(r"[\s,]+", str(raw).strip()) if t}


class GeneSet:
    """Count-only genes found in one GTF: gene_id -> kind, name, contig, strand, span.

    ``loci`` holds the whole-locus spans (count_only_mask_method ig_tr = "locus"):
    {(locus, contig, strand): [(lend, rend), ...]}, 1-based inclusive, set by
    ``derive_loci``.
    """

    def __init__(self):
        self.genes = {}
        self.loci = {}

    def add(self, gene_id, contig, strand, lend, rend, kind, name):
        # Keyed with contig and strand: GENCODE repeats PAR ids, and an id on two
        # contigs must not become one span.
        key = (gene_id, contig, strand)
        g = self.genes.get(key)
        if g is None:
            self.genes[key] = [lend, rend, kind, name]
        else:
            g[0] = min(g[0], lend)
            g[1] = max(g[1], rend)

    def __len__(self):
        return len(self.genes)

    def derive_loci(self, skip=frozenset()):
        """Whole-locus spans of the IG/TR genes, when their mask method is "locus".

        Members are the IG/TR genes (pseudogenes included) whose name places them in a
        locus (count_only_ig_tr_loci) and is not excluded (orphons), on the contig that
        holds most of that locus's members. Per (locus, contig, strand), sorted members
        are split where the gap to the next exceeds count_only_locus_max_gap_bp; each
        group of two or more members gives one first-to-last span. Other members keep
        their gene spans (a lone pseudogene then is neither masked nor counted).
        """
        self.loci = {}
        if mask_method("ig_tr") != "locus":
            return self.loci
        exclude = _cfg("count_only_locus_exclude_name_regex")
        max_gap = int(_cfg("count_only_locus_max_gap_bp"))
        members = defaultdict(list)
        for key, (lend, rend, kind, name) in self.genes.items():
            _gid, contig, strand = key
            if kind not in IG_TR_KINDS or key in skip:
                continue
            if exclude and name and re.search(exclude, name):
                continue
            locus = ig_tr_locus(name)
            if locus is not None:
                members[(locus, contig, strand)].append((lend, rend))
        # The locus lives on the contig holding most of its members; members elsewhere
        # (processed copies such as IGHEP2 inside JAK2 on chr9) keep their own spans.
        per_contig = defaultdict(int)
        for (locus, contig, _strand), spans in members.items():
            per_contig[(locus, contig)] += len(spans)
        main_contig = {}
        for (locus, contig), n in per_contig.items():
            if n > per_contig.get((locus, main_contig.get(locus)), 0):
                main_contig[locus] = contig
        for key, spans in members.items():
            locus, contig, _strand = key
            if contig != main_contig[locus]:
                continue
            groups = []
            for lend, rend in sorted(spans):
                if groups and lend - groups[-1][1] <= max_gap:
                    groups[-1][1] = max(groups[-1][1], rend)
                    groups[-1][2] += 1
                else:
                    groups.append([lend, rend, 1])
            # a lone member is its own gene span, not a locus to fill
            groups = [(l, r) for l, r, n in groups if n >= 2]
            if groups:
                self.loci[key] = groups
        return self.loci

    def locus_intervals(self):
        """{(contig, strand): [(start0, end), ...]} of the whole-locus spans."""
        raw = defaultdict(list)
        for (_locus, contig, strand), spans in self.loci.items():
            raw[(contig, strand)].extend((l - 1, r) for l, r in spans)
        return {k: _merge(v) for k, v in raw.items()}

    def merged_spans(self):
        """{(contig, strand): [(start0, end), ...]}, sorted and disjoint, BED coordinates:
        the whole-locus spans plus every gene's own span."""
        raw = defaultdict(list)
        for (_gid, contig, strand), (lend, rend, _k, _n) in self.genes.items():
            raw[(contig, strand)].append((lend - 1, rend))
        for key, spans in self.locus_intervals().items():
            raw[key].extend(spans)
        return {k: _merge(v) for k, v in raw.items()}


def _merge(spans):
    out = []
    for s, e in sorted(spans):
        if out and s <= out[-1][1]:
            out[-1] = (out[-1][0], max(out[-1][1], e))
        else:
            out.append((s, e))
    return out


def scan_gtf(gtf_path, species=None, extra=None):
    """The count-only genes of a GTF: by annotation, or by the tag LRAA wrote."""
    species = species or organism()
    extra = extra_gene_names() if extra is None else extra
    found = GeneSet()
    ids_seen = defaultdict(int)
    # every gene's extent, for the genes embedded in a whole-locus span
    all_genes = {}
    # models LRAA tagged in an earlier run: counted as tagged, never re-derived
    tagged = set()
    with _open(gtf_path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] not in ("gene", "transcript", "exon"):
                continue
            attrs = f[8]
            gene_id = _attr(attrs, "gene_id")
            if gene_id is None:
                continue
            for org, prefix in _GENE_ID_PREFIX.items():
                if gene_id.startswith(prefix):
                    ids_seen[org] += 1
            key = (gene_id, f[0], f[6])
            g = all_genes.get(key)
            if g is None:
                all_genes[key] = [int(f[3]), int(f[4]), _attr(attrs, "gene_name")]
            else:
                g[0] = min(g[0], int(f[3]))
                g[1] = max(g[1], int(f[4]))
            kind = _attr(attrs, TAG)
            if kind is not None:
                tagged.add(key)
            else:
                kind = classify_gene(
                    gene_id,
                    _attr(attrs, "gene_name"),
                    _attr(attrs, "gene_type") or _attr(attrs, "gene_biotype"),
                    species,
                    extra,
                )
            if kind is not None:
                found.add(
                    gene_id, f[0], f[6], int(f[3]), int(f[4]), kind,
                    _attr(attrs, "gene_name"),
                )
    locus_mode = mask_method("ig_tr") == "locus"
    if not locus_mode:
        # pseudogenes only place and fill whole-locus masks
        for key in [
            k for k, v in found.genes.items() if v[2] == "pseudogene" and k not in tagged
        ]:
            del found.genes[key]
    # Loci come from the annotation only. An LRAA GTF names just the segments that had
    # reads, so its tagged models keep their kinds and are masked by their own spans.
    found.derive_loci(skip=tagged)
    intervals = found.locus_intervals()
    starts = {k: [s for s, _ in v] for k, v in intervals.items()}

    def _in_locus(contig, strand, lend, rend):
        spans = intervals.get((contig, strand))
        if not spans:
            return False
        i = bisect.bisect_right(starts[(contig, strand)], rend - 1) - 1
        return i >= 0 and spans[i][1] >= lend

    # a pseudogene outside every locus span (a processed copy elsewhere) is not counted
    for key in [
        k for k, v in found.genes.items()
        if v[2] == "pseudogene" and k not in tagged and not _in_locus(k[1], k[2], v[0], v[1])
    ]:
        del found.genes[key]
    if locus_mode and found.loci and _cfg("count_only_locus_count_embedded_genes"):
        for key, (lend, rend, name) in all_genes.items():
            if key in found.genes:
                continue
            if _in_locus(key[1], key[2], lend, rend):
                found.add(key[0], key[1], key[2], lend, rend, "embedded", name)
    if ids_seen and species in _GENE_ID_PREFIX and not ids_seen.get(species):
        logger.warning(
            "config organism is '%s' but the gene ids of %s are from %s; the MHC gene "
            "names and the rDNA sequence follow config genome_build (and organism). "
            "Set it with --config_update.",
            species, gtf_path, ",".join(sorted(ids_seen)),
        )
    return found


def split_gtf(gtf_path, gene_set, kept_path, counted_path):
    """Write ``gtf_path`` without its count-only genes (unless ``kept_path`` is None: a
    shard needs no copy of a whole reference annotation), and those genes on their own."""
    keys = set(gene_set.genes)
    n_out = 0
    with _open(gtf_path) as fh, open(kept_path or os.devnull, "wt") as kept, open(
        counted_path, "wt"
    ) as counted:
        for line in fh:
            if line.startswith("#"):
                kept.write(line)
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) >= 9 and (_attr(f[8], "gene_id"), f[0], f[6]) in keys:
                counted.write(line)
                n_out += 1
            else:
                kept.write(line)
    return n_out


def write_mask_bed(spans, path_stem):
    """Stranded BED6 named by its content, so a cache keyed on the path is keyed on it."""
    text = "".join(
        "{}\t{}\t{}\tcounted\t0\t{}\n".format(contig, s, e, strand)
        for (contig, strand) in sorted(spans)
        for s, e in spans[(contig, strand)]
    )
    digest = hashlib.sha256(text.encode()).hexdigest()[:12]
    path = os.path.abspath("{}.{}.bed".format(path_stem, digest))
    if not os.path.exists(path):
        # unique per write: the two strands of a chunk are threads of one process
        tmp = "{}.{}.tmp".format(path, uuid.uuid4().hex)
        with open(tmp, "wt") as ofh:
            ofh.write(text)
        os.replace(tmp, path)
    return path


def load_mask_bed(bed_path):
    """{(contig, strand): (starts, ends)} for ``read_is_masked``; None in, None out."""
    if not bed_path:
        return None
    raw = defaultdict(list)
    with open(bed_path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) >= 6:
                raw[(f[0], f[5])].append((int(f[1]), int(f[2])))
    mask = {}
    for key, spans in raw.items():
        merged = _merge(spans)
        mask[key] = ([s for s, _ in merged], [e for _, e in merged])
    return mask


def shift_mask_bed(bed_path, contig, offset, mini_contig, path_stem):
    """The part of a genome mask on one chunk, in the chunk's own coordinates."""
    out = {}
    for (c, strand), (starts, ends) in (load_mask_bed(bed_path) or {}).items():
        if c != contig:
            continue
        spans = [
            (max(0, s - offset), e - offset)
            for s, e in zip(starts, ends)
            if e > offset
        ]
        if spans:
            out[(mini_contig, strand)] = spans
    return write_mask_bed(out, path_stem) if out else None


def read_is_masked(read, strand, mask, min_overlap_bp=None):
    """True if the read has at least min_overlap_bp aligned bases in a count-only span
    on ``strand``, its transcribed strand. Introns do not count: a read that only spans
    a count-only gene stays in the isoform analysis."""
    if not mask:
        return False
    spans = mask.get((read.reference_name, strand))
    if spans is None:
        return False
    starts, ends = spans
    i = bisect.bisect_right(ends, read.reference_start)
    if i == len(starts) or starts[i] >= read.reference_end:
        return False
    if min_overlap_bp is None:
        min_overlap_bp = int(LRAA_Globals.config["counted_genes_min_overlap_bp"])
    total = 0
    for bs, be in read.get_blocks():
        j = bisect.bisect_right(ends, bs, i)
        while j < len(starts) and starts[j] < be:
            total += min(be, ends[j]) - max(bs, starts[j])
            if total >= min_overlap_bp:
                return True
            j += 1
    return False


def activate_mask(bed_path):
    """Make ``bed_path`` (or None) the mask quant_discard_reason applies in this process."""
    LRAA_Globals.config["counted_genes_mask_bed"] = bed_path
    LRAA_Globals.config["counted_genes_mask_intervals"] = load_mask_bed(bed_path)


class Prepared:
    """What the top-level run needs after ``prepare``."""

    def __init__(self, gtf, mask_bed, counted_gtf, emit_zeros, gene_kinds, work_dir):
        self.gtf = gtf
        self.mask_bed = mask_bed
        self.counted_gtf = counted_gtf
        # quant-only reports every model of the supplied GTF, reads or not; models that
        # come from anywhere else are reported only when reads reached them.
        self.emit_zeros = emit_zeros
        self.gene_kinds = gene_kinds
        self.work_dir = work_dir


def prepare(gtf, reference_gtf, quant_only, work_dir, genome_lengths=None):
    """Recognize the count-only genes; return Prepared, or None when there are none.

    ``reference_gtf`` (config count_only_genes_gtf) is the annotation the genes are
    recognized in. It matters when --gtf is LRAA's own output, as in a quant-only run
    against an earlier LRAA GTF: such a GTF names only genes some read reached, so the
    reference annotation is needed to mask the same spans as the run that made it.
    Without it --gtf is used, and with neither (de novo) the genome build's bundled set
    (bundled_genes_gtf), its contigs named as in ``genome_lengths``.
    """
    if not reference_gtf and not gtf:
        reference_gtf = bundled_genes_gtf(genome_lengths, work_dir)
        if reference_gtf:
            logger.info("count-only genes: no annotation; using the bundled %s", reference_gtf)
    source = reference_gtf or gtf
    if not source:
        logger.warning(
            "count_only_immune_genes is on but there is no annotation to recognize the "
            "genes in (--gtf, or config count_only_genes_gtf); nothing is masked"
        )
        return None
    ref_set = scan_gtf(source)
    gtf_set = ref_set
    if gtf and gtf != source:
        # The run's GTF may name the genes by LRAA's tag only, or by reference id.
        gtf_set = scan_gtf(gtf)
        ref_keys = set(ref_set.genes)
        with _open(gtf) as fh:
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if line.startswith("#") or len(f) < 9 or f[2] != "transcript":
                    continue
                gid = _attr(f[8], "gene_id")
                # LRAA writes gene ids as <gene_name>^<gene_id>
                key = ((gid or "").split("^")[-1], f[0], f[6])
                if key in ref_keys:
                    _l, _r, kind, name = ref_set.genes[key]
                    gtf_set.add(gid, f[0], f[6], int(f[3]), int(f[4]), kind, name)
    if not len(ref_set) and not len(gtf_set):
        logger.warning(
            "count_only_immune_genes is on but no immune gene was recognized in %s "
            "(organism '%s'); nothing is masked",
            source, organism(),
        )
        return None

    os.makedirs(work_dir, exist_ok=True)
    spans = defaultdict(list)
    for s in (ref_set, gtf_set):
        for k, v in s.merged_spans().items():
            spans[k].extend(v)
    mask_bed = write_mask_bed(
        {k: _merge(v) for k, v in spans.items()}, os.path.join(work_dir, "counted_genes_mask")
    )

    def _split(path, gene_set, label, keep=True):
        st = os.stat(path)
        token = hashlib.sha256(
            "{}|{}|{}|{}".format(
                os.path.realpath(path), st.st_size, st.st_mtime_ns,
                sorted(gene_set.genes),
            ).encode()
        ).hexdigest()[:12]
        kept = os.path.abspath(os.path.join(work_dir, "{}.{}.without_counted.gtf".format(label, token)))
        counted = os.path.abspath(os.path.join(work_dir, "{}.{}.counted.gtf".format(label, token)))
        # Reused when complete: downstream resume keys name the file's size and mtime.
        if not os.path.exists(counted + ".ok"):
            split_gtf(path, gene_set, kept if keep else None, counted)
            open(counted + ".ok", "wt").close()
        return kept, counted

    kept = counted = None
    if gtf:
        kept, counted = _split(gtf, gtf_set, "run")
    emit_zeros = bool(quant_only)
    if not quant_only and source != gtf:
        _k, counted = _split(source, ref_set, "reference", keep=False)
    elif quant_only and not len(gtf_set):
        logger.warning(
            "--gtf %s has no model of a count-only gene; their reads are counted on the "
            "models of %s", gtf, source,
        )
        _k, counted = _split(source, ref_set, "reference", keep=False)
        emit_zeros = False

    kinds = {}
    n_by_kind = defaultdict(int)
    for s in (ref_set, gtf_set):
        for key, (_l, _r, kind, name) in s.genes.items():
            if key not in kinds:
                kinds[key] = kind
                n_by_kind[kind] += 1
    logger.info(
        "count-only genes: %d recognized (%s); their reads are masked from isoform "
        "analysis and counted separately",
        len(kinds), ", ".join("{} {}".format(n_by_kind[k], k) for k in sorted(n_by_kind)),
    )
    for (locus, contig, strand), loc_spans in sorted(ref_set.loci.items()):
        logger.info(
            "count-only genes: %s locus masked whole on %s%s: %s",
            locus, contig, strand,
            ", ".join("{}-{}".format(l, r) for l, r in loc_spans),
        )
    return Prepared(kept, mask_bed, counted, emit_zeros, kinds, work_dir)
