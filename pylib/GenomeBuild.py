"""Genome-build presets: one config key selects the bundled per-assembly resources.

config ``genome_build`` (default ``human-GRCh38``) names a folder under
resources/genome_builds/ holding what LRAA bundles for that assembly:

  rDNA_unit.fa         the organism's rDNA repeat unit, aligned to --genome for the rDNA
                       mask (pylib/RdnaMask.py)
  immune_genes.gtf.gz  the count-only immune genes of a reference annotation, used when
                       count_only_immune_genes is on and the run has no annotation
                       (pylib/CountedGenes.py)
  contig_lengths.tsv   the assembly's primary chromosome lengths, compared with --genome
                       at startup (check_genome)

``none`` bundles nothing: no rDNA mask, no immune fallback, no length check. Use it for
synthetic or targeted references (SIRVs, minigenomes) and for assemblies with no preset.

Each piece can be overridden on top of a preset: rdna_mask_fasta (or --rdna_mask_fasta),
count_only_genes_fallback_gtf, the count_only_* name and type patterns, and
count_only_immune_genes itself.
"""

import logging
import os
import re

import LRAA_Globals

logger = logging.getLogger(__name__)

_REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BUILDS_DIR = os.path.join(_REPO_ROOT, "resources", "genome_builds")

# build -> organism (MHC gene names, count_only_mhc_gene_names) and whether an immune
# gene set is bundled. The files themselves are found by name in the build's folder.
BUILDS = {
    "human-GRCh38": {"organism": "human"},
    "mouse-GRCm39": {"organism": "mouse"},
    "mouse-GRCm38": {"organism": "mouse"},
    "arabidopsis-TAIR10": {"organism": "arabidopsis"},
    "none": {"organism": None},
}
DEFAULT_BUILD = "human-GRCh38"
# The build an explicitly set config "organism" implies when genome_build is not set.
_BUILD_OF_ORGANISM = {"human": "human-GRCh38", "mouse": "mouse-GRCm39"}


class GenomeBuildMismatch(Exception):
    pass


def name(build=None):
    b = build if build is not None else LRAA_Globals.config.get("genome_build", DEFAULT_BUILD)
    b = str(b or "none").strip()
    if b not in BUILDS:
        raise ValueError(
            "genome_build {!r} is not one of: {}".format(b, ", ".join(sorted(BUILDS)))
        )
    return b


def resolve(explicit_keys=()):
    """Settle genome_build and organism in LRAA_Globals.config; returns the build.

    ``explicit_keys`` are the config keys the caller set. An explicit organism without
    an explicit genome_build (configurations written before the preset existed) picks
    that organism's default build: human -> human-GRCh38, mouse -> mouse-GRCm39, any
    other -> none. Otherwise organism follows the build unless set explicitly.
    """
    cfg = LRAA_Globals.config
    explicit = set(explicit_keys or ())
    if "organism" in explicit and "genome_build" not in explicit:
        org = str(cfg.get("organism") or "").strip().lower()
        cfg["genome_build"] = _BUILD_OF_ORGANISM.get(org, "none")
        logger.info(
            "config organism '%s' given without genome_build: using genome_build %s",
            org, cfg["genome_build"],
        )
    b = name()
    cfg["genome_build"] = b
    if "organism" not in explicit:
        cfg["organism"] = BUILDS[b]["organism"]
    return b


def _file(build, filename):
    b = name(build)
    if b == "none":
        return None
    path = os.path.join(BUILDS_DIR, b, filename)
    return path if os.path.exists(path) else None


def rdna_fasta(build=None):
    """The build's bundled rDNA repeat unit, or None."""
    return _file(build, "rDNA_unit.fa")


def immune_gtf(build=None):
    """The build's bundled count-only immune gene annotation, or None."""
    return _file(build, "immune_genes.gtf.gz")


def contig_lengths(build=None):
    """{contig: length} of the build's primary chromosomes ({} for none)."""
    path = _file(build, "contig_lengths.tsv")
    if path is None:
        return {}
    out = {}
    with open(path) as fh:
        for line in fh:
            f = line.split()
            if len(f) >= 2:
                out[f[0]] = int(f[1])
    return out


def contig_aliases(contig):
    """The spellings of one contig name across naming styles: chr1 / Chr1 / 1, chrM / MT."""
    base = re.sub(r"^chr", "", contig, flags=re.IGNORECASE)
    names = [contig, base, "chr" + base, "Chr" + base]
    if base.upper() in ("M", "MT"):
        names += ["chrM", "MT", "M", "chrMT", "ChrM"]
    seen = []
    for n in names:
        if n not in seen:
            seen.append(n)
    return seen


def match_contigs(names, genome_contigs):
    """{name: the genome's spelling of it} for each of ``names`` the genome has."""
    genome_contigs = set(genome_contigs)
    out = {}
    for n in names:
        for alias in contig_aliases(n):
            if alias in genome_contigs:
                out[n] = alias
                break
    return out


# A chromosome this much shorter than the build's is taken for a slice of it (a minigenome
# or test region named after its chromosome), not for another assembly: assemblies of
# one organism differ by well under 10% per chromosome.
SLICE_MAX_FRACTION = 0.9


def check_genome(genome_lengths, build=None, log=True):
    """Compare the build's chromosome lengths with --genome's ({contig: length}).

    Returns the number of chromosomes whose length matches exactly. A chromosome of the
    genome (under any naming style) is another assembly's when it is longer than the
    build's, or shorter by less than 10%; any such chromosome raises
    GenomeBuildMismatch. A chromosome much shorter than the build's is a slice
    (minigenome, test region) and is not held against it. A genome with none of the
    build's chromosomes (SIRVs, a renamed slice) is not comparable and passes with a
    warning. ``log`` False: raise on a mismatch but log nothing (a second check of a
    genome LRAA checked at startup).
    """
    b = name(build)
    expected = contig_lengths(b)
    if not expected:
        return 0
    matched = match_contigs(expected, genome_lengths)
    wrong, slices, same = [], [], 0
    for c in sorted(matched):
        have, want = genome_lengths[matched[c]], expected[c]
        if have == want:
            same += 1
        elif have < want * SLICE_MAX_FRACTION:
            slices.append(matched[c])
        else:
            wrong.append("{} is {:,} bp in the genome, {:,} in {}".format(matched[c], have, want, b))
    if wrong:
        raise GenomeBuildMismatch(
            "--genome is not {}: {}. Set config genome_build to the genome's assembly "
            "({}), or to 'none' for a synthetic or targeted reference or an assembly "
            "with no preset.".format(
                b, "; ".join(wrong[:3]) + (" (and {} more)".format(len(wrong) - 3) if len(wrong) > 3 else ""),
                ", ".join(sorted(k for k in BUILDS if k != "none")),
            )
        )
    if not log:
        return same
    if slices:
        logger.warning(
            "genome_build %s: %s %s much shorter than in %s; taken for a slice of it "
            "(set genome_build to 'none' if this is not a %s genome)",
            b, ", ".join(slices[:5]) + (" ..." if len(slices) > 5 else ""),
            "is" if len(slices) == 1 else "are", b, b,
        )
    if not matched:
        logger.warning(
            "genome_build %s: none of its chromosomes (%s, ...) is in --genome, so the "
            "assembly cannot be checked; its bundled resources are used as is",
            b, ", ".join(list(expected)[:3]),
        )
    elif same:
        logger.info("genome_build %s: %d chromosome lengths match --genome", b, same)
    return same


def fai_lengths(fasta_path):
    """{contig: length} from the FASTA's .fai (built by pysam when missing); the
    sequence is not read."""
    fai = fasta_path + ".fai"
    if not os.path.exists(fai):
        import pysam

        pysam.faidx(fasta_path)
    out = {}
    with open(fai) as fh:
        for line in fh:
            f = line.split("\t")
            out[f[0]] = int(f[1])
    return out
