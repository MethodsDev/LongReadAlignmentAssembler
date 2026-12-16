#!/usr/bin/env python3
"""
Predict ORFs (coding regions) on LRAA isoforms with pyTransdecoder (pyTD).

    gffread         LRAA GTF + genome -> <prefix>.cdna.fasta (one spliced sequence per isoform)
    pyTransdecoder  ORFs on the cDNA, optionally kept by homology (diamond/blastp, Pfam),
                    then mapped back to the genome through the GTF (--structures)
    bgzip/tabix     genome-coordinate BED12 of the ORFs, for IGV and region queries

pyTD is the Python port of TransDecoder (github.com/TransDecoder/PyTransDecoder, PyPI
pytransdecoder). It keeps TransDecoder's output names:

    <prefix>.cdna.fasta.transdecoder.{pep,cds,gff3,bed}     transcript coordinates
    <prefix>.cdna.fasta.transdecoder.genome.gff3            genome coordinates
    <prefix>.cdna.fasta.transdecoder.genome.bed.gz(.tbi)    genome coordinates, indexed
    <prefix>.cdna.fasta.transdecoder_dir/                   working files
    <prefix>.blastp.outfmt6, <prefix>.pfam.domtblout        homology hits, when searched
"""

import os, sys
import argparse
import logging
import shlex

sys.path.insert(
    0, os.path.sep.join([os.path.dirname(os.path.realpath(__file__)), "../pylib"])
)

from Pipeliner import Pipeliner, Command

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s : %(levelname)s : %(message)s",
    datefmt="%H:%M:%S",
)
logger = logging.getLogger(__name__)


def main():
    parser = argparse.ArgumentParser(
        description="Predict ORFs on LRAA isoforms with pyTransdecoder (pyTD), "
        "optionally keeping ORFs with homology support, and map them to the genome.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("--genome", required=True, help="Genome fasta file")
    parser.add_argument("--gtf", required=True, help="Input GTF file (LRAA isoforms)")
    parser.add_argument("--output_prefix", required=True, help="Prefix for outputs")
    parser.add_argument(
        "--pytd_exe",
        default="pyTransdecoder",
        help="pyTransdecoder executable (name on PATH or full path)",
    )
    parser.add_argument(
        "-m",
        "--min_prot_length",
        type=int,
        default=50,
        help="minimum protein length (aa) to be considered",
    )
    parser.add_argument(
        "--complete_orfs_only",
        action="store_true",
        default=False,
        help="require complete ORFs (start and stop codon)",
    )
    parser.add_argument(
        "--retain_multiple_orfs",
        action="store_true",
        default=False,
        help="report every non-overlapping ORF that passes selection "
        "(default: the single best ORF per transcript)",
    )
    parser.add_argument(
        "--single_best_only",
        action="store_true",
        default=False,
        help=argparse.SUPPRESS,  # pyTD's default; accepted for older callers
    )
    parser.add_argument(
        "--no_refine_starts",
        action="store_true",
        default=False,
        help="skip start-codon refinement",
    )
    parser.add_argument(
        "--both_strands",
        action="store_true",
        default=False,
        help="also search the reverse complement of each isoform. "
        "By default only the isoform's own strand is searched (pyTD -S), "
        "since LRAA isoforms are stranded.",
    )
    parser.add_argument(
        "--max_qvalue",
        type=float,
        default=0.05,
        help="keep ORFs without homology support whose target-decoy q-value is <= this",
    )
    parser.add_argument(
        "--preset",
        default=None,
        help="use a bundled pyTD coding/start model (e.g. mammal) instead of training "
        "on the input; pyTD recommends one for fewer than ~1,000 transcripts",
    )
    parser.add_argument(
        "--cpu",
        type=int,
        default=1,
        help="pyTD worker processes for ORF scoring (results do not depend on it)",
    )

    parser.add_argument(
        "--blast_search_pep",
        "--blastp_db",
        dest="blast_search_pep",
        type=str,
        default=None,
        help="Protein FASTA for the homology search; ORFs with a hit are kept "
        "regardless of the q-value, and hits assist start refinement. "
        "The search database is built automatically.",
    )
    parser.add_argument(
        "--blast_evalue",
        "--blastp_evalue",
        dest="blast_evalue",
        type=float,
        default=1e-5,
        help="E-value threshold for blastp/diamond search",
    )
    parser.add_argument(
        "--blast_threads",
        "--blastp_num_threads",
        dest="blast_threads",
        type=int,
        default=1,
        help="Number of threads for blastp/diamond",
    )
    parser.add_argument(
        "--blast_tool",
        "--search_method",
        dest="blast_tool",
        type=str,
        choices=["diamond", "blastp"],
        default="diamond",
        help="Homology search tool: diamond (faster) or blastp (NCBI blast+)",
    )
    parser.add_argument(
        "--pfam_search_db",
        "--pfam-search-db",
        dest="pfam_search_db",
        type=str,
        default=None,
        help="Pfam HMM database; ORFs with a Pfam domain are kept (hmmsearch; "
        "hmmpress is run if needed)",
    )

    # TransDecoder v6 options, no longer used
    parser.add_argument("--td_dir", default=None, help=argparse.SUPPRESS)
    parser.add_argument(
        "--blastp_max_target_seqs", type=int, default=1, help=argparse.SUPPRESS
    )

    args = parser.parse_args()

    if args.td_dir:
        logger.warning(
            "--td_dir is ignored: ORFs are predicted with pyTransdecoder (%s)",
            args.pytd_exe,
        )

    if args.blast_search_pep:
        if not os.path.exists(args.blast_search_pep):
            raise FileNotFoundError(
                f"Protein FASTA for homology search not found: {args.blast_search_pep}"
            )
        if args.blast_search_pep.endswith(".dmnd"):
            raise ValueError(
                "--blast_search_pep takes a protein FASTA, not a prebuilt Diamond database (*.dmnd)."
            )
    if args.pfam_search_db and not os.path.exists(args.pfam_search_db):
        raise FileNotFoundError(
            f"Pfam HMM database for ORF retention not found: {args.pfam_search_db}"
        )

    prefix = args.output_prefix
    cdna = f"{prefix}.cdna.fasta"
    td_dir = f"{cdna}.transdecoder_dir"

    pipeliner = Pipeliner("__chckpts")

    # Step 1: one spliced, strand-oriented sequence per isoform, named by transcript_id
    cmd = " ".join(
        ["gffread", "-w", shlex.quote(cdna), "-g", shlex.quote(args.genome), shlex.quote(args.gtf)]
    )
    pipeliner.add_commands([Command(cmd, "gffread_cdna.ok")])

    # Step 2: pyTD, with the GTF as the structures that map ORFs to the genome
    cmd_parts = [
        shlex.quote(args.pytd_exe),
        "-t", shlex.quote(cdna),
        "--structures", shlex.quote(args.gtf),
        "-O", ".",
        "-m", str(args.min_prot_length),
        "--max-qvalue", str(args.max_qvalue),
        "--cpu", str(args.cpu),
    ]
    if not args.both_strands:
        cmd_parts.append("-S")
    if args.complete_orfs_only:
        cmd_parts.append("--complete-orfs-only")
    if args.retain_multiple_orfs:
        cmd_parts.append("--retain-multiple-orfs")
    if args.no_refine_starts:
        cmd_parts.append("--no-refine-starts")
    if args.preset:
        cmd_parts.extend(["--preset", shlex.quote(args.preset)])
    if args.blast_search_pep:
        cmd_parts.extend(
            [
                "--blast-search-pep", shlex.quote(args.blast_search_pep),
                "--blast-tool", shlex.quote(args.blast_tool),
                "--blast-evalue", str(args.blast_evalue),
                "--blast-threads", str(args.blast_threads),
            ]
        )
    if args.pfam_search_db:
        cmd_parts.extend(["--pfam-search-db", shlex.quote(args.pfam_search_db)])

    pipeliner.add_commands([Command(" ".join(cmd_parts), "pytransdecoder.ok")])

    # Step 3: homology hits under stable names for downstream consumers
    if args.blast_search_pep:
        cmd = f"cp {shlex.quote(td_dir + '/blastp.outfmt6')} {shlex.quote(prefix + '.blastp.outfmt6')}"
        pipeliner.add_commands([Command(cmd, "copy_blastp_output.ok")])
    if args.pfam_search_db:
        cmd = f"cp {shlex.quote(td_dir + '/pfam.domtblout')} {shlex.quote(prefix + '.pfam.domtblout')}"
        pipeliner.add_commands([Command(cmd, "copy_pfam_output.ok")])

    # Step 4: sort, bgzip and index the genome-coordinate BED12 that pyTD writes
    genome_bed = f"{cdna}.transdecoder.genome.bed"
    cmd = (
        f"LC_ALL=C sort -k1,1 -k2,2n -k3,3n -o {shlex.quote(genome_bed)} {shlex.quote(genome_bed)} && "
        f"bgzip -f {shlex.quote(genome_bed)} && "
        f"tabix -f -p bed {shlex.quote(genome_bed + '.gz')}"
    )
    pipeliner.add_commands([Command(cmd, "index_genome_bed.ok")])

    pipeliner.run()


if __name__ == "__main__":
    sys.exit(main())
