# Differential TSS and PolyA site usage between cell clusters

<!-- Also the wiki page 'Differential Isoform Usage'; keep the two in step. -->

After a single-cell LRAA run, this page shows how to find genes that use their transcription start (TSS) and polyadenylation (PolyA) sites in different proportions in different cell clusters, and how to relate each such switch to the LRAA isoforms that carry the two sites. The test is DEXSeq run on pseudo-replicates: each cluster's cells are split at random into pseudo-replicates, and DEXSeq tests whether a site's share of its gene's read ends depends on the cluster. This is the method of the LRAA paper.

The scripts are in `util/sc/site_usage/` of the LRAA repository (LRAA v0.54.0 or later). The method is described in more depth in [differential_site_usage_methods.md](differential_site_usage_methods.md).

## What is tested

The features are LRAA's TSS and PolyA sites, grouped by gene. A site's count in a cell is the number of reads whose 5' end (TSS) or 3' end (PolyA) falls within 25 nt of it, counted from the BAM. A significant change finds alternative transcription start and end: alternative first or last exons, tandem TSSs, tandem 3' UTRs, intronic PolyA.

The test is **site first**. It counts the reads' own ends at each site, and each significant switch is then related to the isoforms that carry its two sites: whether the two sites sit on one terminal exon with the same splicing (alternative terminal usage) or come with alternative splicing, and which LRAA isoforms describe each site. The test does not rest on how LRAA's EM shares reads among isoforms that differ only at a terminus, since those isoforms fit most of the same reads.

A site carried by isoforms of more than one gene symbol, or by an unnamed gene, is not tested. PolyA sites that LRAA flags as internally primed are counted, so that their reads do not spill onto a neighbouring site, but are not tested.

## Inputs

All inputs come from one run of the cluster-guided single-cell workflow ([LRAA-singlecell.wdl](../WDL/LRAA-singlecell.wdl) with `single_cell_pipe_mode` set to `cluster-guided`) with gene symbols added. The paper used the reference-guided run. Use LRAA v0.51.0 or later for the run: from v0.51.0 the final quantification is one pooled EM over all cells, so cells of different clusters (and pseudo-replicates of one cluster) don't each get a cluster-specific prior.

| variable below | workflow output | what it is |
|---|---|---|
| `GTF` | `incl_gene_symbols_updated_gtf` (`<sample>.withGeneSymbols.gtf`) | final isoform models, transcript ids prefixed with the gene symbol (`SYMBOL^t:...`) |
| `TX_MAP` | `incl_gene_symbols_updated_id_mappings` (`<sample>.gene_transcript_splicehashcode.withGeneSymbols.tsv`) | transcript id to symbol-prefixed gene, transcript and splice-pattern ids, and exon count |
| `TSS_BED`, `POLYA_BED` | `final_TSS_bed`, `final_PolyA_bed` (`<sample>.LRAA.sc_merged.{TSS,PolyA}.bed`) | LRAA's final TSS and PolyA sites, which include the pooled (initial) run's sites |
| `QUANT` | `final_quant_expr` | the final pooled quantification: each isoform's reads and intron chain |
| `QUANT_TAR` | `final_cluster_exprs_tar` (`<sample>.LRAA.final.cluster_quant.EXPRs.tar.gz`) | one `quant.expr` per cluster, for unique full-length (FSM) read counts per isoform |
| `TRACKING` | `final_tracking` | read-to-isoform assignments; only for the optional read-track step |
| `BAM` | your input | the minimap2 alignments given to LRAA, indexed, with the cell barcode in the `CB` tag |
| `CLUSTERS` | `seurat_cluster_assignments`, or your own | cell barcode and cluster, tab-separated: the cluster file given to the workflow |
| `GENOME` | your input | the genome fasta given to LRAA, indexed (`.fai`) |
| `RDNA_MASK` | build it (below) | the rDNA mask LRAA uses for the genome. Reads overlapping it are discarded, as LRAA discards them |
| `POLYASITE` | download | the PolyASite 2.0 atlas for your genome, e.g. `atlas.clusters.2.0.GRCh38.96.bed.gz` from https://polyasite.unibas.ch/download/atlas/2.0/GRCh38.96/atlas.clusters.2.0.GRCh38.96.bed.gz (human; evidence for PolyA sites) |

**The cluster file** has one cell per line: barcode, tab, cluster label. Labels can be numbers (Seurat clusters) or names such as `CD14_Mono`, made of letters, digits, `_`, `+` and `-` (no spaces or dots, because the label becomes part of file names). Use the file you gave the workflow, so the labels match the per-cluster files in `QUANT_TAR`. A one-line header is allowed: the `x` that R writes over row names, or a line like `cell_barcode<TAB>cluster`. The scripts stop with the line number if a line is malformed, a label is not allowed, or a barcode is in two clusters. In the outputs a cluster is called `Cluster_<label>`.

    x
    AAACAACGACAGTCTA        3
    AAACACCTGCTTCCAC        0
    AAACACCTGGAGGAGG        5

The final sparse matrices also hold barcodes that are in no cluster. The scripts keep only the barcodes in the cluster file.

**The rDNA mask.** LRAA discards reads that overlap copies of the rDNA repeat in the genome. It finds them by aligning an rDNA repeat unit to the genome (the human unit is bundled with LRAA). The mask is not a workflow output; step 0 below builds it with LRAA's code.

## Running it

Set the paths once. `LRAA_HOME` is the LRAA checkout (`/usr/local/src/LRAA` in the sc image), and `P` is the prefix for every output file:

```bash
LRAA_HOME=/path/to/LongReadAlignmentAssembler
U=$LRAA_HOME/util/sc/site_usage
P=sample
CPU=8

GTF=sample.withGeneSymbols.gtf
TX_MAP=sample.gene_transcript_splicehashcode.withGeneSymbols.tsv
TSS_BED=sample.LRAA.sc_merged.TSS.bed
POLYA_BED=sample.LRAA.sc_merged.PolyA.bed
QUANT=sample.LRAA.final.quant.expr
QUANT_TAR=sample.LRAA.final.cluster_quant.EXPRs.tar.gz
TRACKING=sample.LRAA.final.quant.tracking.gz
BAM=aligned.sorted.bam
CLUSTERS=cell_clusters.tsv
GENOME=genome.fa
RDNA_MASK=rdna_mask.bed
POLYASITE=atlas.clusters.2.0.GRCh38.96.bed.gz
```

The file names are examples; use the workflow outputs named in the table above.

**0. The rDNA mask**, once per genome:

```bash
python3 $LRAA_HOME/util/build_rdna_mask_bed.py --genome $GENOME --output $RDNA_MASK --CPU 4
```

Build it on the whole genome given to LRAA: which copies are found depends on the whole genome. It needs `minimap2`, takes a few minutes for a human genome and several GB of memory. For another organism, give its rDNA repeat unit with `--rdna_mask_fasta`. A local LRAA run also leaves the same bed in `__<prefix>.rdna_mask_cache/rdna_mask.<key>.bed`. Without a mask, drop `--rdna_mask_bed` from steps 2 and 5 below.

**1. Site table.** Assigns each LRAA site to a gene and marks which sites can be tested.

```bash
python3 $U/prep_site_table.py --TSS_bed $TSS_BED --PolyA_bed $POLYA_BED --window_TSS 25 \
    --gtf $GTF --gene_trans_map $TX_MAP \
    --output $P.sites.tsv --gene_spans_output $P.gene_spans.tsv
```

**2. Per-cell read counts at each site.** These are counted with LRAA's own rules for site support: the reads LRAA keeps, their ends as LRAA places them after stripping the polyA tail and the untemplated 5' G's, on the transcribed strand, within 25 nt of a site. Use `--HiFi` for PacBio HiFi data (97% identity floor), as in the LRAA run.

```bash
mkdir -p support
python3 $LRAA_HOME/util/sc/site_read_support_to_sparse_matrix.py --bam $BAM \
    --TSS_bed $TSS_BED --PolyA_bed $POLYA_BED --cell_clusters $CLUSTERS \
    --HiFi --genome $GENOME --rdna_mask_bed $RDNA_MASK --max_soft_clip_PolyA 2 \
    --CPU $CPU --output_prefix support/$P

python3 $U/site_counts_from_lraa_support.py --sites $P.sites.tsv --support_prefix support/$P \
    --cell_clusters $CLUSTERS --output_prefix $P
```

`--max_soft_clip_PolyA 2` is the paper's setting. After the polyA tail is stripped, many reads keep one or two non-genomic bases at the 3' end. LRAA's own site rule (0, the script's default) rejects those ends; with 2 they are counted. The setting changes only which read ends are counted, not where the sites are. TSS ends keep LRAA's 0.

**3. DEXSeq on pseudo-replicates**, once per site kind:

```bash
for K in TSS PolyA; do
    Rscript $U/site_usage_dexseq.R --counts_prefix $P --sites $P.sites.tsv --kind $K \
        --cores $CPU --output_prefix $P.dexseq
done
```

**4. Switch events.** Finds the events, annotates them and flags the high-confidence ones:

```bash
for K in TSS PolyA; do
    python3 $U/annotate_site_usage_events.py --dexseq_prefix $P.dexseq --kind $K --sites $P.sites.tsv \
        --gtf $GTF --cluster_quant_tar $QUANT_TAR --genome_fa $GENOME \
        --site_cluster_counts support/$P.$K.cluster_counts.tsv --polyasite_atlas $POLYASITE \
        --output $P.dexseq.$K.events.tsv
done
```

Give both `--genome_fa` and `--polyasite_atlas`, as the paper did. The internal-priming flags on PolyA events (below) depend on them. `A_rich_downstream` needs the genome. `polyA_site_unsupported` uses whichever of the two is given, so it fires more often with only one of them, and is never set with neither.

**5. Tandem or coupled with splicing, from the reads.** For each event's two sites, the reads that end at them show whether the sites share a terminal exon and its splicing (`alt_terminal_usage`: tandem TSSs, tandem 3' UTR) or not (`alt_splicing:terminal_exon`: alternative first or last exon, intronic PolyA; `alt_splicing:internal`: the same terminal exon but different splicing further in). Use the read filters of step 2.

```bash
python3 $U/classify_site_pairs_by_splicing.py \
    --events TSS=$P.dexseq.TSS.events.tsv PolyA=$P.dexseq.PolyA.events.tsv \
    --sites $P.sites.tsv --gene_spans $P.gene_spans.tsv --bam $BAM --cell_clusters $CLUSTERS \
    --HiFi --genome $GENOME --rdna_mask_bed $RDNA_MASK --max_soft_clip_PolyA 2 \
    --CPU $CPU --output $P.dexseq.site_pairs.splicing.tsv
```

Pairs whose reads cannot decide are labelled `unresolved` (too few reads reach across the two sites, as in long 3' UTRs) or `unspliced_site` (the reads at the inner site are unspliced). Step 6 classes them from their isoforms.

**6. The isoforms behind each switch.** Relates every event to the LRAA isoforms that carry its two sites, and gives the undecided pairs of step 5 their class from those isoforms:

```bash
python3 $U/site_events_to_isoforms.py --splicing $P.dexseq.site_pairs.splicing.tsv --sites $P.sites.tsv \
    --quant $QUANT --gtf $GTF --output $P.dexseq.site_pairs.splicing.final.tsv \
    --events TSS=$P.dexseq.TSS.events.tsv PolyA=$P.dexseq.PolyA.events.tsv --events_output_prefix $P.dexseq
```

At each site it takes the gene's most expressed isoform carrying the site (reads in `QUANT`; the gene's own models, or every model at the site if none is the gene's). For an undecided pair it compares the two isoforms' intron chains: the same chain (or both single-exon) is `alt_terminal_usage`; chains that differ only next to the varying end (the 5' end for TSS, the 3' end for PolyA), or one single-exon model, `alt_splicing:terminal_exon`; chains that differ further in, `alt_splicing:internal`. Pairs the reads decided keep their class. Without `QUANT`, `--cluster_quant_tar $QUANT_TAR` sums the per-cluster quantifications instead; these hold only clustered cells, so the most expressed isoform can differ.

It writes:

- `$P.dexseq.site_pairs.splicing.final.tsv`: the step-5 table with the final `splicing_class`, plus `reads_class` (step 5's class), `class_source` (`reads` or `isoforms`) and the two isoforms compared;
- `$P.dexseq.<KIND>.events.isoforms.tsv`: every event with its pair's final `splicing_class`, the gene's isoforms carrying each site (`gained_transcript_ids`, `lost_transcript_ids`), and the isoform that best describes each site with its intron chain (`gained_isoform`, `lost_isoform`, `*_isoform_introns`).

These are the classes and isoform lists of the paper's results and Supplementary Table 1.

**7. Optional: showcase events and read-track data.** Picks dominant, high-confidence switches between well-populated clusters, and gathers the reads to draw them:

```bash
mkdir -p read_tracks
python3 $U/select_showcase_events.py --dexseq_prefix $P.dexseq --splicing $P.dexseq.site_pairs.splicing.tsv \
    --cell_clusters $CLUSTERS --sites $P.sites.tsv --gtf $GTF --cluster_quant_tar $QUANT_TAR \
    --output read_tracks/events.tsv

python3 $U/build_site_event_read_tracks.py --events read_tracks/events.tsv --sites $P.sites.tsv --gtf $GTF \
    --cluster_quant_tar $QUANT_TAR --tracking $TRACKING --bam $BAM --cell_clusters $CLUSTERS \
    --max_reads 30 --outdir read_tracks
```

Candidates are high-confidence events between clusters of at least 200 cells (`--min_cluster_cells`) with at least 50 gene read ends in each (`--min_gene_reads`). A showcase switch must be dominant: the gained site is the gene's most-used site in cluster B and the lost site the most-used in cluster A. For each site it draws the isoform carrying it with the most reads in the cluster that favours the site. On small data, lower both thresholds; the execution test uses `--min_cluster_cells 50 --min_gene_reads 20`. When nothing qualifies, `events.tsv` and `manifest.tsv` hold only their header line. The showcase selection reads the step-5 (read-based) classes, as the paper's showcases did.

The figures are drawn in R with `util/sc/notebook_templates/site_usage_funcs.R`; `testing/single_cells/sc_site_usage/figures.R` is a short example.

## How the test works, and its settings

The test is `site_usage_dexseq.R`. The paper used its defaults throughout.

1. **Clusters.** Clusters with fewer than 30 cells are left out (`--min_cluster_cells 30`).
2. **Site filter.** A site is tested if it holds at least 10% of its gene's read ends (`--min_site_usage 0.1`) in at least one cluster where the gene has at least 20 (`--min_gene_cluster_reads 20`), and has at least 10 read ends over all tested clusters (`--min_site_reads 10`). A gene needs at least two such sites. This keeps sites that are a real alternative in at least one cell type and drops those that are a tiny share everywhere, whose near-zero counts produce spurious significance. Usage is then recomputed over the kept sites, so a gene's tested sites sum to 1 in each cluster.
3. **Pseudo-replicates.** Each cluster's cells are split at random into 3 pseudo-replicates (`--pseudoreps 3`), and read ends are summed per site in each.
4. **DEXSeq.** Sites play the part of DEXSeq's exon bins and genes its groups. Each site is fitted against the rest of its gene, over all tested clusters at once, comparing `~ sample + exon + cluster:exon` with `~ sample + exon` by a likelihood-ratio test: does the site's share of the gene's read ends depend on the cluster, whatever the gene's expression? `perGeneQValue` gives a gene-level q-value, and stageR confirms which sites carry the change. Dispersions are fitted in a fixed number of blocks (`--dispersion_parts 8`), so the results do not depend on `--cores`.
5. **Seeds.** The split is random, so the test is repeated with seeds 1 to 5 (`--n_seeds 5`). A gene is **stable** when q < 0.05 (`--fdr 0.05`) under at least 4 seeds (`--min_stable_seeds 4`). The seeds are fixed, and clusters are taken in a fixed order (numeric labels in numeric order, then names), so a rerun gives the same splits.
6. **Pairwise contrasts.** For stable genes only, each pair of clusters is tested on that pair's pseudo-replicates from seed 1 (3 + 3 = 6), using the dispersions fitted on all clusters. P-values are adjusted (Benjamini-Hochberg) over all pairwise tests.

Events and high confidence (`annotate_site_usage_events.py`):

| setting | default | meaning |
|---|---|---|
| `--fdr` | 0.05 | pairwise adjusted P for an event's site |
| `--min_delta` | 0.2 | minimum change in usage (the site's share of the gene's tested read ends, pi) |
| `--min_gene_reads` | 20 | gene read ends required in each of the two clusters |
| `--min_FSM` | 5 | unique FSM reads required at each of the two sites (high confidence) |
| `--min_separation` | 30 | sites closer than this are flagged `close_sites` |
| `--max_downstream_A` | 7 | a PolyA site with at most this many A's in the 20 genomic bases past it needs no other evidence |
| `--min_polyasite_frac` | 0.10 | a PolyASite cluster within 25 nt counts as evidence if found in at least this share of the atlas's samples |

An **event** is a stable gene and a pair of clusters, A and B, with a site at pairwise adjusted P < 0.05, |delta usage| >= 0.2, and at least 20 gene read ends in each cluster. It pairs the site with the largest significant gain from A to B (the **gained** site) with the site whose usage falls most (the **lost** site).

An event is **high confidence** when all of the following hold:

- it is **reciprocal**: in read ends per million, the gained site rises and the lost site falls, each at least 1.5-fold (`switch_class`);
- at each of the two sites, an isoform carrying it has at least 5 unique FSM reads;
- it has no flags:
  - `monoexonic`: a site carried only by single-exon isoforms;
  - `close_sites`: sites < 30 nt apart;
  - `downstream_TSS_no_FSM`: the gained TSS lies downstream and no isoform starting there has 5 unique FSM reads, which is what 5'-truncated reads look like;
  - `A_rich_downstream`: at least 12 A's in the 20 genomic bases past either PolyA site;
  - `polyA_site_unsupported`: a PolyA site with no polyadenylation signal, no PolyASite support, and more than 7 A's downstream.

## Outputs

`<P>.dexseq.<KIND>.*`, where KIND is TSS or PolyA:

| file | contents |
|---|---|
| `genes.tsv` | one row per tested gene: `q_seed1`..`q_seed5`, `n_seeds_significant`, `median_q`, `stable` |
| `sites.tsv` | one row per tested site: stageR adjusted P per seed, `n_seeds_confirmed` |
| `seed<N>.sites.tsv.gz` | per seed: dispersion, DEXSeq P and adjusted P, gene q, stageR P |
| `cluster_usage.tsv.gz` | per site and cluster: `reads`, `gene_reads`, `usage` |
| `pairwise.tsv.gz` | per stable gene, cluster pair and site: `pvalue`, `padj`, `usage_A`, `usage_B`, `delta_usage` |
| `events.tsv` | one row per event (below) |
| `events.isoforms.tsv` | the events with their splicing class and isoforms (step 6) |

Key columns of `events.tsv`:

| column | meaning |
|---|---|
| `gene_key`, `gene_symbol` | the gene (`SYMBOL\|chrom\|strand`) |
| `cluster_A`, `cluster_B` | the gained site rises from A to B |
| `gained_site` / `lost_site` | the two sites |
| `abs_delta` | the change in usage of the gained site |
| `gained_usage_A`, `gained_usage_B`, `lost_usage_A`, `lost_usage_B` | usage in each cluster |
| `gained_padj`, `lost_padj` | pairwise adjusted P |
| `n_seeds_significant`, `median_q` | the gene's stability |
| `switch_class` | `reciprocal`, `concordant`, `one site changes` or `neither` |
| `gained_max_isoform_uniq_FSM`, `lost_max_isoform_uniq_FSM` | unique FSM reads of the best-supported isoform carrying each site |
| `event_type` | from the isoform models: `tandem_TSS`, `alt_first_exon`, `tandem_3UTR`, `intronic_PolyA`, `alt_last_exon` |
| `gained_site_evidence`, `lost_site_evidence` (PolyA) | polyadenylation signal, PolyASite sample share, downstream A count |
| `flags` | as above; empty when none |
| `high_confidence` | `True` for confident events |

**Picking confident events.** Take rows of `events.isoforms.tsv` with `high_confidence == True` and rank them by `abs_delta`. Its `splicing_class` tells tandem switches from those coupled with splicing, and `gained_isoform` / `lost_isoform` name the isoforms to look at. To find the clearest switches, keep those where the gained site is the gene's most-used site in cluster B and the lost site the most-used in cluster A (`cluster_usage.tsv.gz`). Step 7 above applies that rule.

## Runtime and resources

For the paper's PBMC data (about 85 million reads, 9,936 cells, 14 clusters) on a 16-core workstation:

- site read counting: about 14 min on 14 cores;
- DEXSeq: about 25 min per site kind, using about 1.5 GB per process;
- event annotation, splicing classification and the isoform step: a few minutes.

DEXSeq fits dispersions in 8 fixed blocks, so `--cores` above 8 speeds up only the pairwise step. The execution test (seven genes) takes about 6 min with `CPU=4`.

Software: Python 3 with pysam, numpy, scipy and pandas, and R with DEXSeq, stageR, data.table, argparse, BiocParallel and Matrix; `minimap2` for the rDNA mask. The single-cell image `us-central1-docker.pkg.dev/methods-dev-lab/lraa/lraa-sc:<version>` has all of them, with LRAA at `/usr/local/src/LRAA`; the core image (`lraa-core`, also pushed as `lraa`) does not have DEXSeq. For example:

    docker run --rm -v `pwd`:/data -w /data us-central1-docker.pkg.dev/methods-dev-lab/lraa/lraa-sc:0.54.0 \
        Rscript /usr/local/src/LRAA/util/sc/site_usage/site_usage_dexseq.R --counts_prefix sample \
        --sites sample.sites.tsv --kind TSS --cores 8 --output_prefix sample.dexseq

**Execution test.** `testing/single_cells/sc_site_usage/` runs these steps on seven PBMC genes and checks the expected switches and their isoforms. Run `make test CPU=4`; `make test_string_labels` reruns it with named clusters and checks that the calls are the same; `make figures` draws the read tracks. Its README walks through each step.

## Caveats

- **One donor.** Pseudo-replicates split the cells of one sample, so they capture cell-to-cell sampling variation, not variation between donors, and P values are optimistic in absolute terms. Read a stable call as "reproducible across random splits of the cells", not as a population-level result. Weigh effect size, reciprocity and FSM read support as much as the FDR. With several donors, use donors (or donor x cluster pseudobulks) as replicates instead.
- **5' truncation.** Truncated reads can look like a downstream TSS. The `downstream_TSS_no_FSM` flag and the FSM requirement guard against this, but in nuclear (single-nucleus) data switches to a downstream TSS deserve extra care.
- **Sites LRAA does not call.** Read ends away from any LRAA site are not counted. On the PolyA side these are mostly internally primed ends, which LRAA does not call as sites.
- **Small inputs.** DEXSeq shrinks each site's dispersion toward a trend fitted across all sites, and the switch class uses each cluster's total counts. With few genes, as in the seven-gene test, P values and switch classes differ from a genome-wide run. Run the test on the whole transcriptome.
- **Isoform tie-back.** Step 6 names the most expressed isoform carrying each site. Isoforms that differ only at a terminus share reads in the EM, so this names the best-supported model at the site, not a separately tested isoform switch.

## Attribution

Testing differential usage between single-cell populations with DEXSeq on pseudo-bulk replicates is not new here. It is the approach of **Sierra** (Patrick et al. 2020), which aggregates each cell population into pseudo-bulk profiles used as DEXSeq replicates to call differential polyA-peak usage, and of **SCAPE** (Zhou et al. 2022), which shuffles cells into six pseudo-replicates for DEXSeq. LRAA follows that approach. What LRAA adds is the input (LRAA's TSS and PolyA sites, with per-cell counts from long-read ends), the TSS sites, stageR confirmation, stability over several random splits of the cells, and the support checks and isoform tie-back around the test.

- Patrick R, et al. (2020) Sierra: discovery of differential transcript usage from polyA-captured single-cell RNA-seq data. *Genome Biology* 21:167. doi:10.1186/s13059-020-02071-7
- Zhou R, et al. (2022) SCAPE: a mixture model revealing single-cell polyadenylation diversity and cellular dynamics during cell differentiation and reprogramming. *Nucleic Acids Research* 50:e66. doi:10.1093/nar/gkac167
- Anders S, Reyes A, Huber W (2012) Detecting differential usage of exons from RNA-seq data. *Genome Research* 22:2008-2017. doi:10.1101/gr.133744.111
- Van den Berge K, Soneson C, Robinson MD, Clement L (2017) stageR: a general stage-wise method for controlling the gene-level false discovery rate in differential expression and differential transcript usage. *Genome Biology* 18:151. doi:10.1186/s13059-017-1277-0
- Squair JW, et al. (2021) Confronting false discoveries in single-cell differential expression. *Nature Communications* 12:5692. doi:10.1038/s41467-021-25960-2
