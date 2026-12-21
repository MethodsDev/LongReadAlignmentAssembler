# Genome build presets

LRAA config `genome_build` (default `human-GRCh38`) names one folder here; LRAA reads its
files at startup (`pylib/GenomeBuild.py`):

| file | used for |
|---|---|
| `rDNA_unit.fa` (+ `.fai`) | the rDNA repeat unit aligned to `--genome` for the rDNA read mask (`pylib/RdnaMask.py`) |
| `immune_genes.gtf.gz` | the count-only immune genes, used when `count_only_immune_genes` is on and the run has no annotation (de novo; `docs/count_only_immune_genes.md`) |
| `contig_lengths.tsv` | the assembly's primary chromosome lengths; LRAA stops at startup when a chromosome of `--genome` (named `chr1`, `1` or `Chr1`) is longer than the build's or shorter by less than 10% (another assembly). A much shorter one is taken for a slice (a minigenome or test region named after its chromosome) and only warned about |

| `genome_build` | rDNA unit | immune genes | length check |
|---|---|---|---|
| `human-GRCh38` | U13369.1 | GENCODE v47 | GRCh38 |
| `mouse-GRCm39` | BK000964.3 | GENCODE vM32 | GRCm39 |
| `mouse-GRCm38` | BK000964.3 (link to the GRCm39 copy) | GENCODE vM25 | GRCm38 |
| `arabidopsis-TAIR10` | X52322.1 | none (no immune genes) | TAIR10 |
| `none` | none | none | none |

`none` is for synthetic or targeted references (SIRVs, minigenomes) and for assemblies with no
preset. Each piece can be set on top of any preset, `none` included, with `--config_update`:
`rdna_mask_fasta` (or `--rdna_mask_fasta`), `count_only_genes_fallback_gtf`,
`count_only_genes_builtin: false` (no bundled immune set), `organism` (MHC gene names: `human`,
`mouse`), the `count_only_*` name and type patterns, and `--no_rdna_mask`. A configuration that
sets `organism` without `genome_build` gets that organism's default build (`human` ->
`human-GRCh38`, `mouse` -> `mouse-GRCm39`, any other -> `none`).

## rDNA units

- **human** -- GenBank [U13369.1](https://www.ncbi.nlm.nih.gov/nuccore/U13369.1), the human
  ribosomal DNA complete repeating unit, 42,999 bp: the 45S precursor (5' ETS, 18S, ITS1, 5.8S,
  ITS2, 28S, 3' ETS) plus the intergenic spacer.
- **mouse** -- GenBank [BK000964.3](https://www.ncbi.nlm.nih.gov/nuccore/BK000964.3), the mouse
  ribosomal DNA complete repeating unit, 45,306 bp (Grozdanov et al. 2003, Genomics 82:637-643).
  The sequence does not depend on the assembly, so both mouse builds use it.
- **Arabidopsis thaliana** -- GenBank/ENA [X52322.1](https://www.ncbi.nlm.nih.gov/nuccore/X52322.1),
  "A. thaliana rRNA repeat unit, most frequent IGR type", 10,014 bp (direct submission by
  I. Unfried, University of Vienna, 1990; assembled by the submitter from X15550, X16077, X52637
  and X52320):
  intergenic spacer with the spacer and gene promoters, 18S (4129-5932), 5.8S (6201-6364) and
  25S (6552-9926). Columbia; md5 of the FASTA `90ebdce91eab60e1edc76d7c40205726`.

Why the mask: an assembly's rDNA loci hold a few collapsed, partial repeat-unit copies of a locus
whose real copy number is in the hundreds, so the reads aligned there are deep multi-mapping piles
with no isoform content; annotation marks only small mature-rRNA fragments there, so sequence
homology to the repeat unit, not the GTF, finds them.

## Immune gene sets

The IG and TR genes and pseudogene segments, and the MHC genes LRAA counts apart from isoform
analysis (`count_only_mhc_gene_names`), with all their gene, transcript and exon lines. IG/TR
pseudogenes with an exon over another gene's exon are left out (the run would drop them too). The header records the organism, assembly, source and the lengths of
the contigs the set lies on. Built with `util/misc/build_count_only_genes_bundle.py`, which checks
that the subset gives the same masks and counted models as the full annotation:

    util/misc/build_count_only_genes_bundle.py --gtf <annotation.gtf[.gz]> \
        --genome_fai genome_builds/<build>/contig_lengths.tsv --organism <human|mouse> \
        --assembly <GRCh38|GRCm39|GRCm38> --source "<release>" \
        --output genome_builds/<build>/immune_genes.gtf.gz

| build | source annotation | md5 of the source | genes |
|---|---|---|---|
| human-GRCh38 | GENCODE v47 (Ensembl 113) comprehensive annotation, `gencode.v47.annotation.gtf` (local copy `human.refdata-gex-GRCh38-GENCODE47.gtf`) | `e5724b6b11dc3e203348af218f104823` (uncompressed) | 661 |
| mouse-GRCm39 | GENCODE vM32 (Ensembl 109), https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M32/gencode.vM32.annotation.gtf.gz | `8894cf43646e307f5985b4523407f155` (gz, GENCODE MD5SUMS); `630801a8faf1e140675fdb19db067fb2` uncompressed | 718 |
| mouse-GRCm38 | GENCODE vM25 (Ensembl 100), https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M25/gencode.vM25.annotation.gtf.gz | `0c38fc4ccbc731a2708fc91e7f1c2efd` (gz, matches GENCODE MD5SUMS) | 718 |

GENCODE data are freely available without restriction (https://www.gencodegenes.org/pages/data_access.html).
Cite: Frankish A et al. GENCODE: reference annotation for the human and mouse genomes in 2023.
Nucleic Acids Res 51:D942-D949 (2023).

## Chromosome lengths

The primary chromosomes (`chr1`-`chr22`/`chr19`, `chrX`, `chrY`, `chrM`; Arabidopsis `Chr1`-`Chr5`,
`ChrC`, `ChrM`):

- human-GRCh38: GRCh38 no-alt analysis set (`GRCh38_no_alt.fa.fai`; the same lengths as GENCODE's
  GRCh38 primary assembly).
- mouse-GRCm39: GENCODE `GRCm39.primary_assembly.genome.fa.fai`.
- mouse-GRCm38: UCSC mm10 `chrom.sizes` (https://hgdownload.soe.ucsc.edu/goldenPath/mm10/bigZips/mm10.chrom.sizes).
- arabidopsis-TAIR10: TAIR10 (Phytozome `Athaliana_447_TAIR10.fa.fai`; Chr1-5 equal NCBI
  NC_003070-NC_003076). ChrM is the TAIR10 mitochondrion, 366,924 bp (NCBI's newer Col-0
  NC_037304 is 367,808 bp; a genome carrying that one fails the check: drop or rename it, or use
  `none`).
