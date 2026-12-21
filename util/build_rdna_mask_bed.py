#!/usr/bin/env python3

"""Build the rDNA mask bed that LRAA builds for a genome, for the read-counting utilities that
take --rdna_mask_bed (util/sc/site_read_support_to_sparse_matrix.py,
util/sc/site_usage/classify_site_pairs_by_splicing.py, util/sc/diff_iso_usage/alt_termini_read_check.py,
...). With it they discard the reads LRAA discards: alignments overlapping rDNA-repeat copies in the
genome (pylib/RdnaMask.py).

LRAA aligns an rDNA repeat-unit fasta (by default the one bundled for the genome build,
resources/genome_builds/<build>/rDNA_unit.fa; human-GRCh38 by default) to the genome with minimap2, keeps hits of at least
rdna_mask_min_hit_length bp at rdna_mask_min_per_id % identity, pads them by rdna_mask_pad bp and
merges them. This script calls the same code with LRAA's default settings, so its bed is the one an
LRAA run on that genome uses (a local LRAA run also leaves it in
__<output_prefix>.rdna_mask_cache/rdna_mask.<key>.bed). Pick the build with --genome_build, or
give another rDNA unit with --rdna_mask_fasta, as for LRAA.

Needs minimap2 on the PATH. Aligning the ~43 kb cassette to GRCh38 takes about 1.5 min on 4 threads
and 14 GB of memory (minimap2 indexes the genome). LRAA.wdl in single_cell mode emits this bed
as its rdna_mask_bed output.

When the genome has no rDNA-like sequence the bed is written empty: a mask with no regions.
"""

import argparse
import os
import shutil
import sys
import tempfile

sys.path.insert(0, os.path.join(os.path.dirname(os.path.realpath(__file__)), "..", "pylib"))
import GenomeBuild  # noqa: E402
import RdnaMask  # noqa: E402


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--genome", required=True, help="genome fasta, the one the reads were aligned to")
    p.add_argument("--output", required=True, help="output bed (contig, start, end)")
    p.add_argument("--rdna_mask_fasta", default=None,
                   help="rDNA repeat-unit fasta (default: the one bundled for --genome_build)")
    p.add_argument("--genome_build", default=GenomeBuild.DEFAULT_BUILD,
                   choices=sorted(GenomeBuild.BUILDS),
                   help="use the rDNA unit bundled for this genome build (default: %(default)s); "
                   "'none': the bed is empty unless --rdna_mask_fasta is given")
    p.add_argument("--organism", default=None,
                   help="older form: the rDNA unit bundled for this organism (human, mouse, "
                   "arabidopsis); overrides --genome_build")
    p.add_argument("--CPU", type=int, default=4, help="minimap2 threads")
    a = p.parse_args()

    if not os.path.exists(a.genome):
        sys.exit(f"genome fasta not found: {a.genome}")
    fasta = RdnaMask.resolve_rdna_fasta(a.rdna_mask_fasta, a.organism, a.genome_build)
    if fasta is None:
        open(a.output, "w").close()
        print(f"no rDNA unit for genome_build {a.genome_build}: wrote an empty mask {a.output}", file=sys.stderr)
        return
    with tempfile.TemporaryDirectory(prefix="rdna_mask.", dir=os.path.dirname(os.path.abspath(a.output))) as tmp:
        bed = RdnaMask.build_rdna_mask_bed(a.genome, fasta, cache_dir=tmp, threads=a.CPU)
        if bed is None:
            open(a.output, "w").close()
            print(f"no rDNA-like sequence found in {a.genome}: wrote an empty mask {a.output}", file=sys.stderr)
            return
        shutil.copyfile(bed, a.output)
    n = sum(1 for _ in open(a.output))
    print(f"wrote {a.output}: {n} region(s)", file=sys.stderr)


if __name__ == "__main__":
    main()
