# Counting immune genes apart from isoform analysis

On by default (config `count_only_immune_genes` = `"auto"`) whenever the `genome_build` preset has
immune genes: `human-GRCh38` (the default), `mouse-GRCm39` and `mouse-GRCm38`, in bulk and
single-cell runs, de novo, ref-guided and quant-only. Off for `arabidopsis-TAIR10` and `none`.
When it is on by default and the annotation has no immune gene (a slice without one, say),
LRAA logs that at INFO; when you set it to `true`, the same message is a WARNING. Switch it off,
or on for another build, with

```
--config_update '{"count_only_immune_genes": false}'
--config_update '{"count_only_immune_genes": true, "genome_build": "none", "count_only_genes_fallback_gtf": "my_immune_genes.gtf"}'
```

or, in the workflows, with the inputs `count_only_immune_genes` (unset: the default) and
`genome_build`. The genes are
recognized in the run's annotation (`--gtf`, or `count_only_genes_gtf`). A run with no
annotation (de novo) uses the gene set bundled for the genome build (see "Runs without an
annotation").

## Why

Immunoglobulin (IG) and T-cell receptor (TR) genes are rearranged in each cell, and the MHC
genes differ between people by several percent. Reads from them look wrong against the reference
genome:

- they fall below the percent-identity floor (97% with `--HiFi`);
- their V-to-C introns exceed the intron limit;
- no two cells share a V(D)J junction, so isoform identification reports junctions, not isoforms.

Most reads of some of these genes were therefore lost.

## What it does

1. **Recognize.** IG and TR genes by their annotation type (`gene_type` or `gene_biotype`:
   `IG_C_gene`, `TR_V_gene`, ..., their pseudogene types, and RefSeq-style `C_region`,
   `V_segment`, ...). In an annotation with no type attribute, by name: the patterns in
   `count_only_ig_tr_loci` (case-insensitive, so human `IGHV1-2` and mouse `Ighv1-2` both
   match) require a digit after the segment letter and name the constant genes exactly, so
   TRADD, IGHMBP2 or IGLL1 are not taken. MHC genes by name, from a list per organism
   (`count_only_mhc_gene_names`):
   - human: HLA-A, -B, -C, -E, -F, -G, -DRA, -DRB1/3/4/5, -DQA1/2, -DQB1/2, -DPA1, -DPB1
   - mouse: H2-K1, -D1, -L, -Q1/2/4/6/7/10, -T3/10/22/23/24, -Aa, -Ab1, -Eb1, -Eb2, -Ea

   HLA-DMA, -DMB, -DOA and -DOB are conserved and stay in the normal analysis. Other genes can be
   added by name or id with the config key `count_only_gene_names`.
2. **Mask.** A read with at least 50 aligned bases (`counted_genes_min_overlap_bp`) in masked
   regions, or whose alignment covers a masked region from start to end (deletions allowed, no
   intron inside it) whatever the region's length, on the region's strand, is left out of isoform
   identification and quantification, as rDNA reads are. The second rule catches reads on J and D
   segments, whose exons are often shorter than 50 bases. The region depends on the gene set (`count_only_mask_method`):
   - **IG and TR: the exons** (`exon`, the default) of every transcript of the IG/TR genes and
     pseudogene segments. The other genes inside the IG/TR loci (in GENCODE v47 PRAME, ZNF280A/B,
     PRSS1/2, VPREB1, GGTLC2, IGLL5, TARP and lncRNAs) are neither masked nor counted: they are
     assembled as usual. Reads in the introns and gaps between segments are not masked either, so
     they can still build models there. An IG/TR pseudogene with an exon over an exon of another
     gene on the same strand (a processed copy inside that gene) is neither masked nor counted.
   - **MHC and added genes: each gene's span** (`gene_span`), introns included, so intronic and
     allele-divergent MHC reads are masked too while the other genes of the MHC region (TAP1/2,
     PSMB8/9, complement, ...) are still assembled.

   Either method can be set per set, e.g. `{"ig_tr": "gene_span"}` masks the whole span of every
   IG/TR gene.
3. **Count.** Each masked read is given to one gene and one annotated transcript by exon overlap,
   with no identity floor, no intron limit and no EM. An IG or TR read goes to its constant gene when
   it covers one, otherwise to the gene it overlaps most (a V, D or J segment or a pseudogene). A masked read
   that overlaps no annotated exon enough (by the mask's rule: 50 exonic bases, or a masked exon
   covered start to end; an intronic MHC read fails it) is not counted on a transcript. Transcripts within 10 bases of the
   best overlap are told apart by their introns.
4. **Fold in.** The counts are added to `quant.expr` (TPM is rescaled over all rows),
   `quant.tracking`, the GTF, and the gene-body counts when they are on.

Reads less than half exonic are not counted on a transcript. They go to the gene-body counts if
those are on. `read_assignment.summary.tsv` has a `counted_genes` row per contig and strand with
the masked and the counted reads. The single-cell collated summary
(`*.read_assignment.summary.collated.tsv`) keeps them as rows of level `counted_genes`.

## Runs without an annotation

With no `--gtf` and no `count_only_genes_gtf`, LRAA uses the immune gene set of config
`genome_build` (`resources/genome_builds/<build>/immune_genes.gtf.gz`; `count_only_genes_builtin`,
on by default), or the annotation in config `count_only_genes_fallback_gtf` when set:

- `human-GRCh38`: GENCODE v47; `mouse-GRCm39`: GENCODE vM32; `mouse-GRCm38`: GENCODE vM25. Each
  holds the IG/TR genes and pseudogene segments and the MHC genes, with all their transcripts,
  and gives the same masks and counted models as the full annotation.
- `arabidopsis-TAIR10` and `none` have none: nothing is masked unless an annotation is given.

LRAA checks `--genome` against the build's chromosome lengths at startup and stops on another
assembly (a much shorter chromosome is taken for a slice, with a warning). The bundle's contigs are matched to the genome's names (`chr14` or `14`). Sources and
rebuilding: `resources/genome_builds/README.md`.

Config `genome_build` also selects the rDNA sequence and the organism, which picks the MHC gene
names (`count_only_mhc_gene_names`); under `none` there is no organism and no MHC gene is
counted unless config `organism` is set.

## What the output contains

- Quant-only: every annotated transcript of these genes that is in `--gtf`, with zero counts
  where there are no reads.
- Discovery: annotated transcripts with reads, above `min_isoform_fraction` of the gene. They keep
  their reference ids and carry `counted_gene "constant|segment|pseudogene|mhc|user"` in the GTF. No novel
  isoform of these genes is reported.
- Use the **gene-level counts**. Transcript proportions within these genes come from overlap alone
  and should not be used for differential isoform usage.

`merge_LRAA_GTFs.py` copies these models unchanged: the merged GTF has the union over its inputs.

## When `--gtf` is LRAA's own output

A quant-only run against an earlier LRAA GTF (for example `LRAA.wdl` with `quant_only = true` and
`annot_gtf` set to that GTF, single-cell or not) recognizes the immune genes in that GTF, which
names only the ones that had reads. Give the run the reference annotation in `count_only_genes_gtf`
(config key or workflow input of that name), so that it masks the same regions as the run that
made the GTF. `LRAA-singlecell.wdl` (the deprecated wrapper) passes `initial_annot_gtf` as
`count_only_genes_gtf`; `LRAA.wdl` uses `annot_gtf` unless `count_only_genes_gtf` is set.

## Genome build and rDNA

`genome_build` also picks the rDNA unit LRAA masks (human, mouse, Arabidopsis). Under `none` no
rDNA is masked unless `--rdna_mask_fasta` (or config `rdna_mask_fasta`) gives a sequence.

## Limits

- A normal gene that shares exons with a counted gene loses those reads to it. IGLL5 shares exons
  with IGLJ1 and IGLC1.
- The differential-usage scripts do not skip the counted genes yet: drop transcripts tagged
  `counted_gene` from their results.
- Not available with the standalone chunk pipeline (`scattering = by_chunk`).
- An LRAA GTF names only the segments that had reads, so its tagged models are masked by their
  own exons. Give the reference in `count_only_genes_gtf` when `--gtf` is LRAA's own output (the
  single-cell workflow does), so the run masks what the run that made the GTF masked.
- With `--region`, the counted spans are clipped to the region, and a model that crosses the
  region's edge is not reported.
