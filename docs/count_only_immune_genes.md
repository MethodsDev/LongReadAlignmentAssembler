# Counting immune genes apart from isoform analysis

Off by default. Turn it on with

```
--config_update '{"count_only_immune_genes": true}'          # human
--config_update '{"count_only_immune_genes": true, "organism": "mouse"}'
```

or, in the workflows, with the inputs `count_only_immune_genes` and `organism`. It needs an
annotation: `--gtf` in reference-guided or quant-only runs.

## Why

Immunoglobulin (IG) and T-cell receptor (TR) genes are rearranged in each cell, and the MHC
genes differ between people by several percent. Reads from them look wrong against the reference
genome:

- they fall below the percent-identity floor (97% with `--HiFi`);
- their V-to-C introns exceed the intron limit;
- no two cells share a V(D)J junction, so isoform identification reports junctions, not isoforms.

Most reads of some of these genes were therefore lost.

## What it does

1. **Recognize.** IG and TR genes by their annotation biotype (`IG_C_gene`, `TR_V_gene`, ...;
   pseudogenes are not included). MHC genes by name, from a list per organism:
   - human: HLA-A, -B, -C, -E, -F, -G, -DRA, -DRB1/3/4/5, -DQA1/2, -DQB1/2, -DPA1, -DPB1
   - mouse: H2-K1, -D1, -L, -Q1/2/4/6/7/10, -T3/10/22/23/24, -Aa, -Ab1, -Eb1, -Eb2, -Ea

   HLA-DMA, -DMB, -DOA and -DOB are conserved and stay in the normal analysis. Other genes can be
   added by name or id with the config key `count_only_gene_names`.
2. **Mask.** A read with at least 50 aligned bases inside the span of one of these genes, on the
   gene's strand, is left out of isoform identification and quantification, as rDNA reads are.
3. **Count.** Each masked read is given to one gene and one annotated transcript by exon overlap,
   with no identity floor, no intron limit and no EM. An IG or TR read goes to its constant gene when
   it covers one, otherwise to the V, D or J gene it overlaps most. Transcripts within 10 bases of the
   best overlap are told apart by their introns.
4. **Fold in.** The counts are added to `quant.expr` (TPM is rescaled over all rows),
   `quant.tracking`, the GTF, and the gene-body counts when they are on.

Reads less than half exonic are not counted on a transcript. They go to the gene-body counts if
those are on. `read_assignment.summary.tsv` has a `counted_genes` row per contig and strand with
the masked and the counted reads. The single-cell collated summary
(`*.read_assignment.summary.collated.tsv`) keeps them as rows of level `counted_genes`.

## What the output contains

- Quant-only: every annotated transcript of these genes that is in `--gtf`, with zero counts
  where there are no reads.
- Discovery: annotated transcripts with reads, above `min_isoform_fraction` of the gene. They keep
  their reference ids and carry `counted_gene "constant|segment|mhc|user"` in the GTF. No novel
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

## Organism and rDNA

`organism` also picks the rDNA sequence LRAA masks: human or mouse. For any other organism LRAA
warns and masks no rDNA unless `--rdna_mask_fasta` gives its sequence.

## Limits

- A normal gene that shares exons with a counted gene loses those reads to it. IGLL5 shares exons
  with IGLJ1 and IGLC1.
- The differential-usage scripts do not skip the counted genes yet: drop transcripts tagged
  `counted_gene` from their results.
- Not available with the standalone chunk pipeline (`scattering = by_chunk`).
- De novo runs have no annotation, so nothing is recognized.
- With `--region`, reads of a gene that crosses the region's edge are not counted.
