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
0.01 (default) are retained as high-confidence cells.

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

## Pass-1 priors: where theta comes from (v0.28.0)

This section describes per-cluster quantification as done by `WDL/LRAA_quant_by_cluster.wdl`.
The single-cell mode does not use it: it quantifies once, over all cells (see "Per-Cluster
Pseudobulk" above), reading the full BAM for both passes and normalizing coverage itself, like
any bulk run. The section is kept for standalone per-cluster runs.

Two-pass quantification estimates isoform abundances first, then uses them to
apportion reads compatible with more than one isoform. In per-cluster quantification
those two passes read DIFFERENT files, and a third file supplies the splice graph:

    --bam_for_sg       shared merged normalized BAM   -> splice graph
    --bam_for_priors   this cluster's normalized reads -> pass-1 theta
    --bam              this cluster's full reads       -> pass-2 assignment

The graph is shared so every cluster is scored against an identical isoform set;
without that, clusters discover different isoforms and their output tables cannot be
placed side by side. Normalization here means coverage thinning to
`normalize_max_cov_level` with an `XW` tag recording how many reads each survivor
stands for, so a thinned BAM is a weighted sample rather than a subset -- which is
why pass 1 can use it (ratios survive thinning) while pass 2 uses the full BAM
(counts do not).

The shared graph BAM is normalized TWICE — each cluster BAM is thinned, the results are merged,
and the merged file is thinned again — so its `XW` weights are compounded and, because both passes
hash the same read names with the same default seed, correlated. MEASURED on `chr19.2M` with 31
clusters: summed `XW` recovers the original read count to 0.08 % after one pass and reaches 4.53x
it after the second.

Those compounded weights still do not perturb an abundance, but not because the weight is walled
off from quantification — it is not. XW weighting is default-on (`LRAA.py:1238`) and honoured by
EM (`EM.py:90`), `Quantify.py` (`:1849`, `:1871`, `:2244`) and `TranscriptFiltering.py:589`,
reached through `LRAA_Globals.register_read_weight` (`LRAA.py:1400`, `:1428`, `:1471`) rather than
by the `get_normalization_weight` name, which is why grepping that one symbol understates it.
`LRAA.py:1227-1232` is explicit that there is no configuration in which the graph honours the tag
while EM ignores it.

The protection is which consumer READS which file. The sg BAM is opened only for graph
construction. Its compounded weights ARE summed there — `Splice_graph.py:608` is an arithmetic
consumer — but by no EM or quantification consumer, so the effect stays topology-mediated. The
weights that do
reach EM come from the other two inputs, and both are sound: `--bam` is refused outright if it
carries `XW`, so its reads weigh exactly 1 during pass-2 apportionment (ties broken on 3'-end
agreement); `--bam_for_priors` carries SINGLE-pass weights, measured accurate to 0.08 %, which is
what theta is estimated from. The sg BAM also supplies nobody's multipaths — the cluster-merged
GTF's isoforms, the priors reads (`LRAA:6288`) and the full BAM's reads (`LRAA:6502`) are each
resolved independently against the shared structure from their own alignments.

What the compounding can still affect is which features the shared graph contains, since three
support thresholds are absolute read counts rather than fractions. That exposure, the immune
fractional criteria, and the measurement that would settle it are in
`docs/coverage_normalization.md`.

`--bam_for_priors` exists because pass 1 previously read whichever file supplied the
graph. In per-cluster quantification that is the POOLED BAM, so each cluster's
ambiguous reads were apportioned using population-average abundances. The visible
symptom was every cluster reporting an identical `reads_total`, since that figure is
a count over the pass-1 BAM.

Precedence is in `_first_pass_assignment_bam` (`LRAA`): priors BAM if given, else
today's behaviour unchanged -- under `--stream_reads` the coverage-normalized BAM,
otherwise the BAM being quantified. A caller passing no priors BAM is unaffected, so
bulk and pseudobulk are untouched.

MEASURED: varying only the priors file, holding `--bam` and `--bam_for_sg` fixed on
one cluster of a chr19 fixture, moves 152 of 654 transcripts in read assignment and
215 in TPM while total reads barely change (24,084.3 -> 24,084.7) -- reads are
redistributed among isoforms, which is what a different apportionment looks like.

Whether cluster-local or pooled theta is more ACCURATE is not established; it would
need ground truth, such as a simulation with known per-cluster isoform usage. What
is established is that the choice changes results, and that cluster-specific
quantification against a shared graph is the historical intent (tag `LRAA_v0.17.5`,
whose `--bam_for_sg` help text reads "use this BAM file for splice-graph evidence").
That tag has no theta pass, so it cannot speak to theta's source.

Chunked and unchunked agree exactly -- 0 of 654 transcripts differ -- on ONE cluster
of a chr19 2 Mb fixture at 10 chunks, once the reads cut selection severs are matched
across all three inputs. That is the whole tested scope; broader parity is UNMEASURED
and it does not replace a whole-genome correctness check. Method and the ways this
comparison goes wrong: `docs/chunked_quant_parity_evaluation.md`.
