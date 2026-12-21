# Bundled resources

## `human_rDNA_cassette.fa`

The human ribosomal DNA complete repeating unit, GenBank
[U13369.1](https://www.ncbi.nlm.nih.gov/nuccore/U13369.1), 42,999 bp. Contains the
45S precursor rRNA transcription unit (5' external transcribed spacer, 18S, ITS1,
5.8S, ITS2, 28S, 3' external transcribed spacer) plus the intergenic spacer.

Used as the default `--rdna_mask_fasta` reference: at startup LRAA aligns this
sequence against `--genome` (whole genome, or one chunk's mini-genome under
`--chunk`) with `minimap2`, and reads whose alignment overlaps a hit are excluded
from splice-graph construction, coverage normalization, and quantification (see
`--no_rdna_mask` to disable, `--rdna_mask_fasta` to substitute a different
organism's cassette).

Rationale: the reference genome's rDNA loci (GRCh38 acrocentric short arms, plus
several unplaced/decoy scaffolds) carry a handful of collapsed, partial repeat-unit
copies. A locus's true in-vivo copy number is far higher and mostly absent from the
assembly, so the reads that do align there are extreme, low-mapping-quality
multi-mapping piles with almost no isoform content of their own -- Ensembl/GENCODE
annotates only the small mature-rRNA fragments (e.g. `5.8S`) as genes at these
positions, leaving the much larger 18S/28S/spacer footprint unannotated and
therefore unmaskable by GTF biotype alone. Sequence homology to the repeat unit,
not genome annotation, is what actually identifies these reads.

## `mouse_rDNA_cassette.fa`

The mouse ribosomal DNA complete repeating unit, GenBank
[BK000964.3](https://www.ncbi.nlm.nih.gov/nuccore/BK000964.3), 45,306 bp. Used instead of
the human one when config `organism` is `mouse`
(`--config_update '{"organism": "mouse"}'`). For any other organism no rDNA is masked
unless `--rdna_mask_fasta` supplies its sequence.

## `human_count_only_genes.GRCh38.gtf.gz`

The count-only immune genes of GENCODE v47 (Ensembl 113, GRCh38): the IG and TR genes and
pseudogenes, the other genes inside the IG/TR locus spans, and the MHC genes LRAA counts
apart from isoform analysis (docs/count_only_immune_genes.md), with all their transcript and
exon lines. Used when `count_only_immune_genes` is on and the run has no annotation (de novo)
and config `organism` is `human`. The header records the assembly and the contig lengths, which
LRAA checks against `--genome`. Built with

    util/misc/build_count_only_genes_bundle.py --gtf gencode.v47.annotation.gtf \
        --genome_fai GRCh38_no_alt.fa.fai --organism human --assembly GRCh38 \
        --source "GENCODE v47 (Ensembl 113)" --output resources/human_count_only_genes.GRCh38.gtf.gz

which checks that the bundle gives the same masks and counted models as the full annotation.
