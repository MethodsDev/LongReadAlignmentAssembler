# LRAA single-cell mode

Single-cell analysis is part of the main workflow, `WDL/LRAA.wdl` (workflow `LRAA_wf`):
set `single_cell = true`. A run:

1) runs LRAA once over the whole library: de novo, ref-guided (`annot_gtf`), or quant-only
   (`quant_only = true` with `annot_gtf`), with the alignment-mismapping filter as in bulk;
2) builds cell-by-gene, isoform and splice-pattern sparse matrices from that run's read tracking
   (with `sc_nucseq`, also the gene-body matrices);
3) optionally clusters cells: Seurat on the gene matrix (default, after the emptyDrops cell
   filter), or your own cluster table (`cell_clusters_tsv`), or not at all
   (`sc_cluster_cells = false`);
4) with clusters, splits the pooled quantification into one pseudobulk quant per cluster: every
   read row of the tracking is credited to the cluster of its cell barcode. No second
   quantification is run, so every cluster's ambiguous reads keep the fractions the one pooled
   EM gave them.

`WDL/LRAA-singlecell.wdl` is a deprecated wrapper kept for one release (see the end of this page).
Cluster-guided isoform discovery (per-cluster LRAA runs merged into one catalog) was removed after
LRAA v0.54.0; use v0.54.0 to reproduce an earlier cluster-guided result.

## Inputs

Required:
- `sample_id` – label for outputs
- `referenceGenome` – FASTA file (indexed) for the reference genome
- `inputBAM` – single-cell long-read BAM with cell barcode and UMI tags (`cell_barcode_tag` CB,
  `read_umi_tag` XM by default)
- `single_cell` – true

Optional:
- `annot_gtf` – GTF to guide discovery, or to quantify against with `quant_only = true`
- `HiFi` – set true for HiFi reads
- `oversimplify` – comma-separated contigs (e.g., "chrM" or "chrM,MT") to oversimplify
- `main_chromosomes` – space-separated contigs to shard
- `scattering` – `by_chromosome` (default) builds the cell matrices per contig shard and merges
  them (`sc_sparse_from_shards`, default true); `off` builds them in one pass over the tracking
- `cell_clusters_tsv` – your own cell clusters (`cell_barcode<TAB>cluster`; a header row
  `cell_barcode cluster` is skipped). Skips the empty-droplet filter and Seurat
- `sc_cluster_cells` (true) – false: no clustering and no pseudobulk, matrices only
- `ref_annot_gtf_source_gene_symbols` – reference GTF whose gene names are put on the matrices'
  features (gffcompare names LRAA ids)
- `emit_rdna_mask_bed` (true) – write the rDNA mask bed

Resources: as for bulk `LRAA.wdl` (`cpu`, `cpuScattered`, `memoryGB`,
`memoryGBPerWorkerScattered`, the `chunk*` inputs, `diskSizeGB`), plus
`memoryGBbuildSparseMatrices` (64), `memoryGBFilterCells` (32), `memoryGBSeurat` (32) and the
sparse matrix build tuning `sparseMatrixCsvEngine` (`direct` by default: no CSV parser, 4.1x faster
than the python engine; `python` and `c` select the pandas readers) and `sparseMatrixGzipLevel`
(`1` by default for faster compression).

Cell filter (emptyDrops; runs when clustering with Seurat):
- `enable_filter_good_cells` (true), `fdr_threshold` (0.01), `lower_threshold` (unset), `filter_seed` (1)
- `emptydrops_alpha` ("Inf"; a number, or "estimate" to fit it), `emptydrops_retain` (unset: the
  barcodeRanks knee)
- outputs `sc_filtering_summary` (cell counts plus the emptyDrops call: DropletUtils version,
  alpha requested/used, retain and lower used, barcodes tested and limited, seed, FDR) and
  `sc_emptydrops_table` (every barcode: Total, LogProb, PValue, FDR, Limited; gzipped TSV)

Seurat clustering parameters (defaults mirror the included R pipeline):
- `min_cells` (10), `min_features` (1000), `percent_mt_max` (20.0), `mt_pattern`
  (`^(MT-|mt-|g:(chrM|MT|M):)`; matches conventional mitochondrial gene symbols and
  annotation-free LRAA gene IDs on `chrM`, `MT`, or `M`)
- `npcs` (12), `resolution` (0.6), `n_variable_features` (2000), `seed` (1)

Single-nucleus libraries:
- `sc_nucseq` (false) – opt-in single-nucleus mode for snRNA-seq, where most reads are unspliced
  pre-mRNA. Never switched on from the data. When true:
  - the LRAA run also does gene-body counting (config key `gene_body_counts`, see
    `docs/single_nucleus_intronic_gene_counts.md`): every read is credited to one gene, intronic
    and partly spliced reads included, and classed spliced (S), unspliced (U) or ambiguous (A).
    This holds de novo and ref-guided, where reads are credited to the genes of the models the
    run reports, and in `quant_only` mode, where they are credited to `annot_gtf`'s genes.
    Isoform outputs are unchanged
  - `gene_full` (S + U + A) matrices are built next to the standard gene matrix, which stays as it is
  - empty-droplet filtering calls cells on `gene_full`, and Seurat clusters on it, with
    `min_features_nucseq` (1000) in place of `min_features` and variable genes ranked within bins
    of log10 gene span (gene_full counts grow with gene length)
  - inputs should be strand-specific (oriented 10x / Kinnex reads): an unspliced read can only
    take its aligned strand. LRAA logs a warning per contig-strand when more than 20% of spliced
    reads align against their transcribed strand, and the run total is written to
    `sc_gene_body_strand_check`
- `min_features_nucseq` (1000) – Seurat's `min.features` under `sc_nucseq`
- `min_features_nucseq_min_passing_cells` (200), `min_features_nucseq_min_passing_frac` (0.5),
  `min_features_nucseq_adaptive_quantile` (0.10), `min_features_nucseq_lower_bound` (100) – with
  `sc_nucseq` and `enable_filter_good_cells`, `min_features_nucseq` is lowered for a shallow
  library: when fewer nuclei than `..._min_passing_cells`, or less than `..._min_passing_frac` of
  them, reach it, Seurat uses their `..._adaptive_quantile` of detected genes instead, never below
  `..._lower_bound`. The value used and why are in `seurat_min_features`

See `WDL/example_inputs/LRAA.singlecell.inputs.json` for a starting template, and
`WDL/TerraWorkflowConfigs/LRAA.singlecell.*.config.json` for Terra.

## Outputs

The LRAA run (same names as a bulk run):
- `mergedGTF` – reconstructed transcripts (null with `quant_only`)
- `mergedQuantExpr` – pooled (all cells) quant.expr
- `mergedQuantTracking` – read-to-isoform tracking (.gz); read names start with
  `<barcode>^<UMI>^`
- `tssBed`, `polyaBed`, `splicePatternCollapsedGTF`, `mismappingFilterLog`, ...

Cell matrices (all barcodes, including those in no cluster):
- `sc_gene_sparse_tar_gz`, `sc_isoform_sparse_tar_gz`, `sc_splice_pattern_sparse_tar_gz` –
  tarballs of gene / isoform / splice-pattern sparse matrices
- `sc_gene_transcript_splicehash_mapping`
- `sc_read_assignment_summary`

With `sc_nucseq = true` (all null otherwise):
- `mergedGeneBodyTracking` – the gene-body sidecar (`<prefix>.quant.gene_body.tracking.gz`), one
  row per read and gene with its splice class
- `sc_gene_full_sparse_tar_gz` – gene x barcode counts including intronic reads; the matrix cell
  filtering and clustering used
- `sc_gene_spliced_sparse_tar_gz`, `sc_gene_unspliced_sparse_tar_gz`,
  `sc_gene_ambiguous_sparse_tar_gz` – its S, U and A parts; all four share one feature and one
  barcode list, so S + U + A = gene_full entry for entry
- `sc_gene_body_cell_stats` – per barcode: `gene_full`, `spliced`, `unspliced`, `ambiguous`,
  `n_genes_full`, `spliced_frac`, `unspliced_frac` (the intronic fraction; high in nuclei)
- `sc_gene_body_strand_check` – one row: units (contig-strands), `spliced_reads_checked`,
  `spliced_reads_antisense`, `antisense_frac`, the thresholds, and `verdict` (`stranded`,
  `unstranded_or_reverse`, or `too_few_spliced_reads`)
- `seurat_gene_spans_tsv`, `seurat_variable_features_tsv`, `seurat_min_features`

Cell filter and clustering (null with `cell_clusters_tsv`):
- `sc_filtered_{gene,isoform,splice_pattern,gene_full}_sparse_tar_gz`, `sc_good_cell_barcodes`,
  `sc_filtering_summary`
- `seurat_cluster_assignments`, `seurat_umap_pdf`, `seurat_umap_with_clusters_tsv`, `seurat_rds`,
  `seurat_rds_initial`

Per-cluster pseudobulk (with clusters):
- `sc_cluster_exprs_tar` – one quant.expr per cluster (`<sample_id>.<cluster>.LRAA.quant-only.quant.expr`),
  the pooled quantification summed over the cluster's cells; `RPM_total_reads` there is per
  million of the cluster's assigned reads, so it equals TPM. Isoforms the mismapping filter
  removed are left out
- `sc_cluster_read_partition` – assigned reads per cluster, and of barcodes in no cluster
  (`__unclustered__`: counted in the cell matrices, in no cluster's pseudobulk)
- `cluster_gene_counts_matrix`, `cluster_gene_TPM_matrix`, `cluster_isoform_counts_matrix`,
  `cluster_isoform_TPM_matrix`, `cluster_isoform_counts_forDiffIsoUsage` – cluster pseudobulk
  matrices built from those files
- There is no per-cluster tracking output: a read's cluster is the cluster of the cell barcode
  leading its read name in `mergedQuantTracking`

Other:
- `incl_gene_symbols_*` – the matrices (filtered ones when the filter ran) with gene symbols,
  when `ref_annot_gtf_source_gene_symbols` is given, plus the gffcompare tracking and the
  renamed GTF
- `rdna_mask_bed` – the rDNA mask LRAA uses for `referenceGenome` (regions whose alignments it
  discards), for the differential site-usage utilities' `--rdna_mask_bed`
  (docs/single_cell_differential_usage.md); skipped with `emit_rdna_mask_bed = false`

When the alignment-mismapping filter removes isoforms, the tracking the cell matrices are built
from is the filter's corrected copy (removed isoforms' rows dropped, their shared reads re-split
over the surviving isoforms; docs/alignment_mismapping_filter.md), so the GTF, quant.expr,
tracking, cell matrices and pseudobulk agree.

## How to run

With miniwdl (local backend):

```bash
miniwdl run WDL/LRAA.wdl \
  single_cell=true \
  sample_id=PBMC10k \
  referenceGenome=/path/genome.fa \
  inputBAM=/path/reads.bam \
  annot_gtf=/path/annotation.gtf
```

With Cromwell:

```bash
java -jar cromwell.jar run WDL/LRAA.wdl \
  --inputs WDL/example_inputs/LRAA.singlecell.inputs.json
```

Notes:
- Ensure the reference FASTA is indexed (.fai) and the BAM is indexed (.bai).
- The single-cell steps run in the `docker_sc` image (R/Seurat and the LRAA utilities).

## The deprecated LRAA-singlecell.wdl

`WDL/LRAA-singlecell.wdl` (workflow `LRAA_singlecell_wf`) stays for one release so that method
configs written for it keep running. It calls `LRAA.wdl` with `single_cell = true` and keeps the
former input names (`initial_annot_gtf`, `precomputed_cluster_assignments_tsv`,
`scattering_init`, `init_config_update_json`, ...) and the former basic-mode outputs (`init_*`,
`filtered_*`, `good_cell_barcodes`, `filtering_summary`, `seurat_*`, `incl_gene_symbols_*`,
`rdna_mask_bed`), plus the pseudobulk outputs above. It stops, before any LRAA task, when
`single_cell_pipe_mode` is `cluster-guided` or `precomputed_init_gtf` /
`precomputed_init_quant_tracking` is given. Inputs that only steered cluster-guided discovery
are accepted and ignored. The former `final_*` and `prelim_*` outputs are gone.
