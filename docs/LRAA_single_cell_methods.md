# LRAA Single-Cell RNA-seq Automated Workflow

LRAA's single-cell mode is part of its Workflow Description Language (WDL) workflow
(`WDL/LRAA.wdl`, `single_cell = true`), enabling portable execution across cloud platforms,
high-performance computing clusters, and local compute environments.

Unless otherwise noted, all isoform discovery and quantification steps apply the LRAA
algorithms described above, with parameters adapted for single-cell data characteristics as
specified below.


## Input and Preprocessing

The single-cell mode requires a coordinate-sorted, indexed BAM file of long-read single-cell
RNA-seq data aligned to a reference genome, the reference genome in FASTA format, and cell
barcode annotations embedded in BAM read tags. Cell barcodes are read from a configurable BAM
tag (default: `CB` for 10x Genomics convention), and unique molecular identifiers (UMIs) read
from a separate tag (default: `XM`). Reference gene annotations in GTF format are optional for
discovery but required for quantification-only operation. Cell cluster assignments may be
supplied as a tab-separated file mapping cell barcodes to cluster identifiers; otherwise the
workflow clusters the cells itself.

## Workflow

Isoform Discovery and Quantification: LRAA performs transcript isoform discovery and
quantification once, on the complete dataset, by pooling all single-cell reads into a unified
pseudobulk analysis. This step constructs a splice graph from all cell barcodes combined,
treating the dataset as conventional bulk RNA-seq, so one catalog of expressed isoforms is
built across the entire cell population and one EM apportions every ambiguous read using
isoform proportions estimated from all cells. During quantification, read tracking
information is recorded for each aligned read, capturing the cell barcode, read name,
assigned isoform(s), splice structure, and assignment confidence. This tracking file serves as
the foundation for the single-cell count matrices and the per-cluster pseudobulk.


Single-Cell Sparse Matrix Construction: For each unique cell barcode in the dataset, reads are
aggregated at three hierarchical levels: (1) gene-level counts, summing all reads assigned to
any isoform of a gene; (2) isoform-level counts, tallying reads assigned to specific transcript
isoforms; and (3) splice pattern-level counts, grouping reads by unique splice junction
combinations regardless of transcript identity. Splice patterns are encoded as hash codes
derived from the ordered sequence of intron coordinates (as inspired by Isosceles), enabling
detection of alternative splicing events independent of full-length isoform reconstruction.
The matrices include every barcode with assigned reads, whether or not it is later called a
cell or assigned to a cluster.

Cell Quality Filtering: To distinguish genuine cells from empty droplets and low-quality cells,
an optional filtering step applies the DropletUtils `emptyDrops` statistical framework (Lun et
al., 2019). The gene-level sparse matrix is analyzed to model the ambient RNA profile from
low-count barcodes and compute false discovery rates (FDR) for each barcode under the null
hypothesis that observed counts arise solely from ambient contamination. Barcodes with FDR ≤
0.01 (default) are retained as high-confidence cells. The call is made explicit so that it does
not depend on the installed DropletUtils defaults: the ambient overdispersion `alpha` is always
passed (default `Inf`, a plain multinomial; `estimate` fits it from the ambient barcodes), and
`retain`, the UMI total above which a barcode is a cell without testing, is the barcodeRanks knee
unless given. The Monte Carlo seed is fixed (default 1). The filtering summary records the
DropletUtils version, alpha as requested and as used, retain and lower as used, the number of
barcodes tested and the number whose p-value was limited by the iteration count; the full
per-barcode emptyDrops table (barcode, Total, LogProb, PValue, FDR, Limited) is written too. The
sc image pins DropletUtils 1.32.1 (Bioconductor 3.23).

Cell Clustering: Cells are clustered using a Seurat-based workflow implemented in R that
applies standard single-cell normalization, dimensionality reduction, and graph-based
clustering to the filtered gene-level sparse matrix. The workflow follows conventional Seurat
practices: (1) genes expressed in fewer than `min_cells` cells (default: 10) are filtered to
remove rare features; (2) cells expressing fewer than `min_features` genes (default: 1000) or
exceeding `percent_mt_max` mitochondrial content (default: 20%) are removed as low-quality; (3)
raw counts are log-normalized to 10,000 reads per cell; (4) the top `n_variable_features`
highly variable genes (default: 2000) are identified via variance-stabilizing transformation;
(5) principal component analysis (PCA) is performed using the top variable genes, retaining
`npcs` components (default: 12); (6) a shared nearest neighbor (SNN) graph is constructed in
PCA space and clustered using the Louvain algorithm at resolution `resolution` (default: 0.6);
and (7) Uniform Manifold Approximation and Projection (UMAP) is computed for visualization.
Cell clustering results are exported as a tab-separated assignment file mapping each cell
barcode to its cluster identifier. When cluster assignments are supplied, filtering and
clustering are skipped and the supplied clusters are used; clustering can also be turned off,
leaving the count matrices as the result.

Per-Cluster Pseudobulk: Per-cluster pseudobulk expression (one quant.expr per cluster, and the
cluster pseudobulk count and TPM matrices) is obtained by summing, for each cluster, the pooled
read assignments of its cells. No second quantification is run: a cluster's ambiguous reads
keep the fractions the pooled EM gave them. Quantifying each cluster separately would instead
divide a cluster's ambiguous reads by that cluster's own isoform proportions, so the cells (or
pseudo-replicates) of a cluster would share a cluster-specific prior and between-cluster
differential usage tests would see differences introduced by that prior. Reads from
unclustered barcodes are in no cluster's pseudobulk, and their total is reported in a
per-cluster read partition table. In these per-cluster files `RPM_total_reads` is per million
of the cluster's assigned reads, so it equals TPM: the cluster's own mapped-read total is not
counted. Isoforms removed by the alignment-mismapping filter are left out of the pseudobulk. No
per-cluster tracking file is written; a read's cluster follows from the cell barcode that leads
its read name in the pooled tracking (`<barcode>^<UMI>^<read>`).

Reference Annotation Gene Symbol Integration: To facilitate interpretation and integration with
reference annotations, an optional gene symbol incorporation step annotates LRAA-discovered
isoforms with official gene symbols from a reference GTF. This procedure uses `gffcompare` to
align the LRAA GTF against a reference annotation (eg. GENCODE), identifying matching or
overlapping loci and transferring gene symbols to LRAA transcripts based on structural
similarity. Matching criteria include exact matches, contained matches, and
intron-chain-compatible matches, with priority given to transcripts exhibiting high structural
concordance. After gene symbol assignment, all single-cell sparse matrices (gene, isoform, and
splice pattern levels) are updated to similarly incorporate the gene symbols into the
LRAA-assigned feature identifiers (genes, isoforms, and splice patterns).


## Computational Workflow Architecture and Optimization

The workflow leverages parallel execution: discovery and quantification are parallelized
across genomic contigs when `main_chromosomes` is specified, and the single-cell matrices are
then built per contig shard and merged. Resource allocation is configurable through workflow
inputs, with separate memory and CPU parameters for discovery and quantification, clustering,
and matrix-building tasks.

The workflow produces comprehensive outputs, including intermediate files for quality control
and debugging: the GTF, the pooled quantification and tracking files, pseudobulk expression
matrices, sparse single-cell matrices, Seurat objects, UMAP visualizations, and gene symbol
mappings.

All source code, WDL workflows, and documentation are publicly available at
https://github.com/MethodsDev/LongReadAlignmentAssembler under the BSD 3-Clause License.


## References

Hao Y, Hao S, Andersen-Nissen E, Mauck WM, Zheng S, Butler A, Lee MJ, Wilk AJ, Darby C, Zager
M, Hoffman P, Stoeckius M, Papalexi E, Mimitou EP, Jain J, Srivastava A, Stuart T, Fleming LM,
Yeung B, Rogers AJ, McElrath JM, Blish CA, Gottardo R, Smibert P, Satija R. (2021). Integrated
analysis of multimodal single-cell data. *Cell*, 184(13), 3573-3587.e29.

Lun ATL, Riesenfeld S, Andrews T, Dao TP, Gomes T, participants in the 1st Human Cell Atlas
Jamboree, Marioni JC. (2019). EmptyDrops: distinguishing cells from empty droplets in
droplet-based single-cell RNA sequencing data. *Genome Biology*, 20(1), 63.

Pertea G, Pertea M. (2020). GFF Utilities: GffRead and GffCompare. *F1000Research*, 9, 304.

## Quantifying one cluster on its own

The single-cell mode quantifies once, over all cells, and per-cluster counts come from that one
pooled quant (see "Per-Cluster Pseudobulk" above). There is no separate per-cluster quantification
workflow. To quantify a cluster's reads by themselves, split the BAM by cluster (set
`sc_emit_cluster_bams = true` in `LRAA.wdl` to get the per-cluster BAMs as outputs
`sc_cluster_bams` / `sc_cluster_cell_lists`, or run `util/sc/partition_bam_by_cell_cluster.py`)
and run `WDL/LRAA.wdl`, or `LRAA --quant_only`, on
that cluster's BAM like any bulk sample. Each such run builds its own splice graph and its own
abundance estimates from that cluster's reads.
