version 1.0

import "subwdls/Partition_data_by_chromosome.wdl" as PartByChr
import "subwdls/LRAA_runner.wdl" as LRAA_runner
import "subwdls/LRAA_chunk_scatter.wdl" as ChunkScatter
import "subwdls/LRAA-build_sparse_matrices_from_tracking.wdl" as BuildMatrices
import "subwdls/LRAA_singlecell_tasks.wdl" as SCTasks


workflow LRAA_wf {
     input {
        String sample_id
                 
        File referenceGenome 
        File inputBAM
        # INTERNAL PLUMBING, not a user knob. Splice-graph evidence supplied by the
        # CALLING workflow: the single-cell final quant normalizes every cluster bam,
        # merges them, normalizes the merge once more, and hands that ONE bam to all
        # per-cluster quant jobs (LRAA_quant_by_cluster.wdl), so every cluster is
        # quantified against the same splice graph while counting only its own reads.
        # Supplying it IS the statement "already normalized, do not normalize again":
        # no_norm is derived from it below rather than offered separately, since
        # no_norm alone means "build the splice graph from uncapped depth", which is
        # not a thing to offer. Prefixed `internal_` so a workspace still binding the
        # old top-level `bam_for_sg` / `no_norm` fails on an unknown input rather than
        # quietly changing what the splice graph is built from.
        File? internal_bam_for_sg
        File? internal_bam_for_sg_index
        # INTERNAL PLUMBING, the same shape and the same reason as
        # internal_bam_for_sg above, and a DIFFERENT ROLE. Three bams, three roles,
        # per run:
        #
        #   inputBAM                 the full library. Pass 2 assigns THESE reads.
        #   internal_bam_for_sg      the splice graph. Shared across sibling runs and
        #                            never reconstructed here.
        #   internal_bam_for_priors  pass-1 theta. THIS run's own normalized reads.
        #
        # Unset, pass 1 falls back to the splice-graph bam whenever stream_reads is on
        # (LRAA:_first_pass_assignment_bam), which is the default -- and in the
        # cluster-guided shape that bam is ONE file shared by every cluster, so theta
        # comes from POOLED evidence and each cluster's ambiguous reads are apportioned
        # by every OTHER cluster's expression. It looks like it worked, because each
        # cluster still reports its own totals: observed 32 clusters all reporting
        # reads_total 94,908 while assigning 24,083 / 27,616 / 17,414 / ...
        #
        # Prefixed `internal_` for the reason internal_bam_for_sg is: which reads
        # estimate theta is a role the CALLING workflow fills from files it produced,
        # not a knob a workspace binds. Wanted in ALL THREE scattering modes -- `off`
        # is a single whole-genome invocation, and it still runs a pass 1.
        File? internal_bam_for_priors
        File? internal_bam_for_priors_index
        # INTERNAL PLUMBING, same shape and same reason as internal_bam_for_sg above:
        # ONE chunk plan, produced once by the calling workflow from the WHOLE
        # pre-partition bam and handed to every sibling run, so all of them cut at
        # identical positions. Without it each per-cluster run selects cuts on its own
        # bam, so the shared internal_bam_for_sg gets sliced at a different geometry per
        # cluster and the clusters stop being comparable -- exactly what supplying one
        # splice-graph bam was for. GEOMETRY ONLY: num_total_reads and discovery come
        # from each consuming run, never from the plan.
        #
        # Consumed by by_chunk AND by by_chromosome. by_chromosome is NOT an unchunked
        # path: subwdls/LRAA_runner.wdl passes --chunk unconditionally, so each
        # chromosome shard chunks its contig INSIDE itself and, without a plan, picks
        # those cut positions from that shard's own bam. The plan is genome-wide and
        # per-contig, so a shard restricted with --contig just uses its contig's entry.
        # Do not "simplify" this back to by_chunk-only: doing so silently restores
        # per-cluster chunk boundaries in the mode the single-cell pipeline defaults to.
        #
        # off is the one mode that does not take a plan -- it is a single whole-genome
        # invocation, so there is no sibling run for its geometry to have to match --
        # and supplying one there is refused in validate_scattering rather than dropped.
        File? internal_chunk_plan
        File? annot_gtf
        # --polyA_known: trusted cleavage-site BED/GTF that waives the internal-priming
        # veto (v0.43.0). Default unset => the veto applies to every A-rich read candidate.
        File? polyA_known
        Boolean HiFi = false
         
        String main_chromosomes = "" # ex. "chr1 chr2 chr3 chr4 chr5 chr6 chr7 chr8 chr9 chr10 chr11 chr12 chr13 chr14 chr15 chr16 chr17 chr18 chr19 chr20 chr21 chr22 chrX chrY chrM"

        # Contigs the whole-genome partition extracts concurrently. 1 is the
        # historical serial pass and stays the default because the same subworkflow
        # serves the per-cluster partitions, where a wide cpu reservation cannot be
        # placed; see the call site below for the measurement and the tradeoff. Set 4
        # for a whole-genome single-cell run, where this step is dead time at the head
        # of the pipeline on an otherwise idle box.
        Int partition_workers = 1

        # HOW the work is divided across tasks. Chunking itself is unconditional in
        # all three; what differs is where the chunks run.
        #
        #   off             one LRAA task for the whole (optionally filtered)
        #                   genome, chunked internally under its own cpu_budget.
        #   by_chromosome   one task per contig, each chunked internally. The
        #                   makespan floor is the longest contig.
        #   by_chunk        one make-chunks task, a scatter of one task per CHUNK,
        #                   then one merge. The floor is one chunk, and the leaves
        #                   are small enough to run preemptible.
        #
        # main_chromosomes is a CONTIG FILTER in every mode, not the mode switch it
        # used to be: by_chromosome partitions those contigs, by_chunk restricts the
        # partition to them, and off passes a single name through as --contig.
        #
        # by_chunk is not accepted by validate_scattering; the mode and everything
        # implementing it stay in the tree, and re-enabling it is that case statement
        # alone. The comparison below is why by_chromosome is what callers get.
        #
        # by_chromosome is the DEFAULT because by_chunk's per-leaf fixed cost swamps
        # the work in each leaf on a real genome. MEASURED on a live GRCh38 cell-line
        # submission: 475 chunk leaves, each 8.8-16.7 minutes end to end, containing
        # 0-82 SECONDS of LRAA compute -- 4.9 minutes of compute across a 10-leaf
        # sample whose leaves billed 89.2 minutes between them, and 4 of those 10 did
        # no work at all. The narrow spread against 0-82 s of work is what identifies
        # the cost as fixed per leaf rather than data-dependent.
        #
        # by_chunk still wins on WALL CLOCK when the backend can place leaves in
        # parallel -- that scatter finished in 20.3 minutes against ~108 for the same
        # cell line on one 16-core box -- so it stays available and is the right choice
        # when turnaround matters more than resource-hours. It is no longer what you
        # get without asking.
        String scattering = "by_chromosome"
        # Preemptibility of the per-chunk leaf tasks in by_chunk mode. The only
        # preemptible knob surfaced here: a chunk leaf is short, independent and
        # cheap to redo, whereas a chromosome shard or a merge is long-running and
        # loses substantial work to a preemption.
        Int chunkPreemptible = 3

        # by_chunk resource knobs, forwarded to subwdls/LRAA_chunk_scatter.wdl.
        # Optional on purpose: unset takes that subworkflow's defaults, which are
        # measured from a whole-genome PBMC run and documented there. Named with a
        # chunk prefix where they would otherwise collide with this workflow's own
        # cpu/memoryGB, which size a chromosome shard rather than a 10 Mb chunk.
        Int? chunkMakeChunksCpu
        Int? chunkMakeChunksMemoryGB
        Int? chunkCpu
        Int? chunkMemoryGB
        Int? chunkMergeCpu
        Int? chunkMergeMemoryGB
        String? region # example: "chr1:100000-200000"; when set, workflow will not split by chromosome and will pass --region to LRAA
        String? oversimplify # comma-separated contig names to run in oversimplify mode
        
        Float? min_per_id
        Boolean no_EM = false
        # Apportion an ambiguous read by how well its 3' end agrees with each
        # candidate transcript, or split it flat. True makes pylib/EM.py use a flat
        # 1.0 weight instead of the computed one, so it CHANGES REPORTED NUMBERS.
        # Reaches all three scattering modes: by_chromosome and off as LRAA's own
        # --no_weight_reads_by_3prime_agreement, by_chunk as a config override on
        # each leaf. Until now it reached none of them -- no workflow declared it,
        # and on a chunked run LRAA parsed the flag and then dropped it, because
        # its config key is the NEGATION of its dest and _NEGATED_CONFIG_FLAGS did
        # not map the pair.
        Boolean no_weight_reads_by_3prime_agreement = false
        # LRAA_Globals.config overrides for this run, as a JSON object, e.g.
        # '{"prune_uncapped_alt_TSS": true}'. Reaches all three scattering modes:
        # LRAA's --config_update for by_chromosome and off, the leaf worker config for
        # by_chunk. This is how a setting with no CLI flag is set from a workflow, and
        # how a calling workflow gives its phases different settings.
        String? config_update_json
        # Gene-body counts (single-nucleus mode): every read of the run's final quant,
        # intronic ones included, credited to a gene and classed spliced / unspliced /
        # ambiguous, in mergedGeneBodyTracking. Sets LRAA's gene_body_counts config key
        # in every scattering mode, merged into config_update_json there rather than
        # here. Isoform outputs are unchanged by it.
        Boolean gene_body_counts = false
        # Immune genes (immunoglobulin, T-cell receptor, MHC) recognized in the annotation
        # are masked from isoform analysis and counted separately (LRAA config
        # count_only_immune_genes, docs/count_only_immune_genes.md). count_only_genes_gtf
        # is the reference annotation to recognize them in, for a run whose annot_gtf is
        # LRAA's own output. organism (human, mouse, or another name) picks the MHC gene
        # names and the rDNA sequence LRAA masks.
        Boolean count_only_immune_genes = false
        File? count_only_genes_gtf
        String organism = "human"
        Boolean quant_only = false
        # TSS cap calibration (v0.47.0): whether the library carries the untemplated-G
        # cap signature, and its baseline, decided ONCE on the whole bam before any
        # sharding (calibrate_TSS_cap_signature, util/calibrate_TSS_cap_signature.py)
        # and handed to every shard with the config, so no shard decides from its own
        # subset of the reads. Skipped under quant_only, and when config_update_json
        # already sets TSS_cap_signature.
        Boolean run_TSS_cap_calibration = true
        # INTERNAL PLUMBING: a calibration made elsewhere (its config keys, as JSON).
        # A caller running several LRAA_wf calls over parts of one library passes the
        # first run's, so the later runs take the library's decision instead of
        # scanning their own sparse reads. Given, the task only merges it into
        # config_update_json.
        String? internal_cap_calibration_json
        # Whole-genome alignment-mismapping filter, ON BY DEFAULT. Runs once as a
        # dedicated post-merge task (alignment_mismapping_filter) on the merged
        # genome-wide gtf + quant, never per shard -- the per-shard LRAA runs pass
        # --no_filter_mismappings. Removes isoforms that are alignment/strand-
        # mismapping artifacts of a much-higher-expressed transcript. No-op under
        # quant_only. Requires referenceGenome (always available here).
        Boolean filter_mismappings = true
        # Return the depth-normalized BAM(s) the splice graph was built from. Single-cell
        # workflows that call this one set this false; they never surface the file, and
        # delocalizing it would cost them storage for nothing.
        Boolean retain_normalized_splice_graph_bam = true
        # The splice-pattern-collapsed gtf and the TSS/PolyA site beds. On by default,
        # so an ordinary bulk run publishes them. Single-cell sets this false for the
        # PER-CLUSTER discovery runs: those gtfs are inputs to a cross-cluster merge,
        # so collapsing them would spend a task per cluster on a result nobody reads,
        # and the answer that matters is the one taken from the merged catalog.
        Boolean emit_splice_pattern_collapse = true
        Boolean rescue_unassigned_reads_via_transcriptome_alignment = true
        Int min_mapping_quality = 0
        Int min_mapping_quality_for_final_quant = 0

        # If set, the count_bam step is skipped and this value is passed to LRAA as --num_total_reads
        Int? num_total_reads
        # Barcodes accepted as real cells. Without it the supporting-cell filter
        # trusts every barcode in the BAM, which is only safe when the BAM was already
        # restricted to called cells.
        File? cell_list

        String cell_barcode_tag = "CB"
        String read_umi_tag = "XM"

        # Chunked mode is UNCONDITIONAL -- there is no `chunk` input to turn it off. The
        # scatter below parallelises per CONTIG, so a whole-genome run's makespan is its
        # longest chromosome and more cores cannot shorten it. Chunking is what breaks
        # that floor: it splits each contig-strand at low-coverage positions between
        # annotated loci INSIDE the per-contig task, runs the pieces concurrently under
        # that task's one --cpu_budget, and merges. On chr1 at budget 8: 2.8x end to end,
        # and peak RSS 3.58 GB against 10.03 GB.
        #
        # That memory property is why the toggle is gone rather than merely defaulted on.
        # An unchunked run's peak scales with the contig it holds, so supporting both
        # modes meant every memory number here had to be a function of input size or of
        # cpu; with only one mode, peak follows chunk concurrency and chunk width and the
        # two fixed numbers below say all there is to say. A workspace still binding
        # `chunk` will fail on an unknown input rather than quietly change modes.
        #
        # Works in all three modes, so nothing is lost by forcing it: quant_only with
        # annot_gtf is quant-only, annot_gtf alone is ref-guided discovery, neither is de
        # novo. Chunked discovery agrees with unchunked EXACTLY on chr21 -- 1460 = 1460
        # models, 0 of 11,811 GTF rows differing, in both rescue configurations. LRAA's
        # one refusal is --quant_only without a gtf, which has nothing to quantify and
        # which an unchunked run refuses too.
        # CHUNK GEOMETRY, in megabases. Both are 0 = "leave LRAA's own default
        # alone" (10 Mb spacing, 1 Mb window), NOT optional-and-unset.
        #
        # Why a sentinel instead of Float?: a Terra sample table cannot hold an
        # EMPTY numeric attribute, so a `Float?` bound to a table column forces a
        # value into every row -- and there is no value meaning "default". With 0
        # a table can carry 1 / 0.1 on the arabidopsis rows and 0 everywhere else,
        # which is how a single submission spans corpora that need different
        # geometry. Set from the Terra UI instead of a table? Then leaving these
        # at 0 is the same as not touching them.
        #
        # EXACTLY 0 is the sentinel. A negative is NOT swallowed as "default" --
        # it is passed through, and LRAA refuses it at cut selection
        # (PipelineError, "refusing to extract or merge a partial result",
        # MEASURED). That is deliberate: mapping a negative to the default would
        # turn a mistyped arabidopsis row into a silent DEFAULT-GEOMETRY run,
        # which is the one failure this whole input exists to prevent -- a
        # plausible, wrong result that looks like everyone else's.
        #
        # The cost of 0-as-sentinel is that a genuinely ZERO-width wiggle window
        # -- accept only the exact grid position, sever whatever that costs -- is
        # not expressible here. Use the CLI flag or --config_update if ever wanted.
        #
        # Sizing follows approx_MB_per_cut for CPU only; see the per-shard block
        # below, where memory is deliberately a fixed box.
        Float approx_MB_per_cut = 0
        Float approx_MB_per_cut_wiggle_window = 0
        # Chunk each contig-STRAND separately, splitting the whole bam by orientation
        # first as a serial phase. OFF by default: the strandless ordering splits inside
        # each chunk, concurrently with every other chunk, and removes the largest
        # serial phase a chunked run has -- 151.2 s against 255.2 s on the same input.
        #
        # Named for what setting it DOES. It replaces a `strandless_chunks` input that
        # read as a double negative once strandless became the default, and whose false
        # case emitted no flag at all, so asking for strand-first silently got you
        # strandless. A workspace still binding the old name will fail on an unknown
        # input rather than quietly run the other mode.
        #
        # Neither ordering needs num_total_reads from the caller. LRAA counts the library
        # itself before any chunking, with the same -F 0x904 policy as the count_bam
        # task below, so the scattered and direct paths agree and neither depends on
        # the caller getting `samtools view -c` right.
        Boolean chunk_by_strand = false

        # Turn chunking OFF inside each LRAA invocation: the whole contig-strand in
        # one worker, as LRAA ran before chunking became the default in v0.25.0.
        #
        # Chunking is otherwise unconditional and agrees with unchunked on the
        # models -- MEASURED on a SIRV ref-free run at v0.28.1, 68 transcripts and
        # 68 intron chains either way, Jaccard 1.00000. What differs is the IDS:
        # chunked discovery namespaces every model as <unit_id>@<id>, and the merged
        # outputs carry no `# LRAA version` / `# LRAA CMD:` header. So this exists
        # for callers whose results must line up with unchunked history at the id
        # level -- the SIRV and MORF benchmark corpora, whose every prior deposit is
        # unchunked -- not because chunked output is wrong.
        #
        # Named for what setting it DOES, like chunk_by_strand and unlike the `chunk`
        # input this does not revive: a Boolean whose false case silently meant "the
        # other mode" is what made that one worth removing.
        Boolean no_chunk = false

        # Two-pass streaming quantification; see subwdls/LRAA_runner.wdl's task input
        # for detail. ON by default since v0.25.0, matching LRAA's own default.
        Boolean stream_reads = true

        #  non-scattered runs
        # Cores for the LRAA task: its cpu request AND the --cpu_budget it divides across
        # work units. numThreadsPerWorker and num_parallel_contigs multiplied instead:
        # 5 x 3 asked LRAA for up to fifteen cores on a five-core task.
        Int cpu = 5
        # Override for the whole-genome box below.
        Int? memoryGB
        # The box a WHOLE-GENOME (non-scattered) run gets. One number, not a function of
        # the input BAM: every run chunks, so peak RSS is how many chunks run at once
        # times what one chunk holds, and neither term scales with library size.
        Int memoryGB_whole_genome = 32

        # scattered runs
        # Per-shard, not uniform: chr1 and chrM used to request the SAME 5 cores despite
        # differing 25x in chunk count, so chr1's chunk phase was core-starved while chrM's
        # sat mostly idle on cores it had no chunks to fill. Computed below from each
        # shard's own contig length, one array entry per contig_index; this stays an
        # OVERRIDE (unset = computed), the same shape as memoryGBPerWorkerScattered below --
        # a caller that still wants one fixed value for every shard can ask for it explicitly.
        Int? cpuScattered
        # Ceiling on the COMPUTED per-shard value only; an explicit cpuScattered above
        # ignores it. 16 matches the fleet-standard n2-standard-16 box this pipeline was
        # benchmarked on.
        Int max_cpu_per_chunked_shard = 16
        # OVERRIDE (unset = computed per shard below), like cpuScattered: any concrete
        # value is applied to every shard and the read-based sizing never runs.
        Int? memoryGBPerWorkerScattered
        # FLOOR of the computed per-shard box. A shard's peak follows the reads it holds
        # at once -- chunks running concurrently x reads per chunk -- not the length of
        # the contig it was handed, so a normal chunked shard stays well under this.
        Int memoryGB_per_chromosome_shard = 16
        # The computed box grows past the floor only when a shard holds many reads at
        # once, which in practice means a short contig that cannot be cut: chrM, as one
        # 16.5 kb chunk, carried 28% of a 10x 3' PacBio library (50.7 M reads, 7.0 GB of
        # shard BAM) and peaked at 22.4 GiB in its 16 GiB box. MEASURED (Neomet_pool021,
        # v0.44.2, quant-only, 2026-10-06): chrM 7.0 GB in flight -> 22.4 GiB; chr1
        # ~0.32 GB in flight (1.97 GB / ~25 chunks x 4 concurrent) -> 3.6 GiB, i.e.
        # ~3 GiB + 2.8 GiB per in-flight GB. The defaults below (8 + 4 x GB) keep ~1.5x
        # headroom over that line. Two points only: recalibrate on discovery-mode shards.
        Float memoryGB_base_per_chromosome_shard = 8.0
        Float memoryGB_per_inflight_bam_GB = 4.0
        # Ceiling on the computed value only; an explicit memoryGBPerWorkerScattered wins.
        Int max_memoryGB_per_chromosome_shard = 128
        
        
        Int diskSizeGB = 256
        String docker = "us-central1-docker.pkg.dev/methods-dev-lab/lraa/lraa-core:latest"

        # Build each contig shard's single-cell sparse matrices alongside that
        # shard's quantification, so the library-wide build becomes a streaming
        # merge instead of one 12 h single-threaded pass over the merged
        # tracking file. single_cell mode turns it on by itself (sc_sparse_from_shards,
        # with scattering = by_chromosome); meaningless without cell barcodes.
        #
        # by_chromosome ONLY, which since v0.32.0 is also the default for every
        # phase. The partition has to be one a feature cannot straddle, and
        # features are contig-disjoint: verified on run A's own outputs, 0 of
        # 152,492 genes, 0 of 326,517 splice hashes and 0 of 327,261 transcripts
        # span two contigs on GENCODE v44.
        #
        # The case this excludes in practice is `off`, which takes the
        # LRAA_direct path instead of the scatter below, so no shard artifact is
        # produced at all and the merge would get an empty list. Callers refuse
        # the combination up front rather than letting that happen.
        #
        # by_chunk is no longer selectable (validate_scattering rejects it), but
        # were it re-enabled it would be excluded here too: a gene CAN straddle a
        # chunk boundary, which is exactly the cross-partition summing this
        # design exists to avoid.
        Boolean build_sc_sparse_shards = false
        String docker_sc = "us-central1-docker.pkg.dev/methods-dev-lab/lraa/lraa-sc:latest"
        Int memoryGBscShardSparse = 8
        # Core budget for the one-off count_bam task, forwarded as its
        # samtools_threads at the call below. MUST stay in step with the task's own
        # default: this call input wins, so leaving it at 16 would keep the cpu:16
        # reservation and cap only the thread count. The task's comment carries the
        # measurement that puts the knee at 5.
        Int countBamThreads = 5

        # ===== Single-cell mode (single_cell = true) =====
        #
        # One LRAA run over the whole library, as for bulk -- de novo, ref-guided
        # (annot_gtf) or quant-only (quant_only + annot_gtf) -- with reads carrying a
        # cell barcode (cell_barcode_tag) and UMI (read_umi_tag). After it:
        #   1. cell x feature sparse matrices (gene, isoform, splice pattern) from the
        #      run's read tracking; with sc_nucseq, also the gene-body matrices
        #      (gene_full = spliced + unspliced + ambiguous, and the three parts);
        #   2. cells and clusters: emptyDrops (enable_filter_good_cells), then Seurat
        #      on the gene matrix (gene_full with sc_nucseq) -- or the clusters given in
        #      cell_clusters_tsv, which skip both -- or no clusters (sc_cluster_cells =
        #      false, and no cell_clusters_tsv);
        #   3. with clusters, per-cluster pseudobulk: the run's own quant split by the
        #      cluster of each read's cell (no second quantification, no per-cluster EM),
        #      one quant.expr per cluster and cluster x gene/isoform count/TPM matrices;
        #   4. with ref_annot_gtf_source_gene_symbols, gene symbols on the matrices;
        #   5. the rDNA mask bed (emit_rdna_mask_bed).
        # Every single-cell input below is ignored unless single_cell is true; with
        # single_cell false this workflow is the bulk workflow, unchanged.
        Boolean single_cell = false

        # Single-nucleus libraries (snRNA-seq), mostly unspliced pre-mRNA. Turns on LRAA's
        # gene_body_counts (as the gene_body_counts input does) and builds the gene-body
        # matrices; cell filtering and clustering then use gene_full, cells need
        # min_features_nucseq genes, and variable genes are picked within gene-length
        # bins. Inputs should be strand-specific. docs/single_nucleus_intronic_gene_counts.md
        Boolean sc_nucseq = false
        Int min_features_nucseq = 1000
        # With sc_nucseq and filtered (called) nuclei, min_features_nucseq is a target, not
        # a hard floor: when fewer than min_features_nucseq_min_passing_cells nuclei, or
        # less than min_features_nucseq_min_passing_frac of them, reach it, Seurat uses
        # their min_features_nucseq_adaptive_quantile of detected genes instead, never
        # below min_features_nucseq_lower_bound; the value used is in seurat_min_features.
        Int min_features_nucseq_min_passing_cells = 200
        Float min_features_nucseq_min_passing_frac = 0.5
        Float min_features_nucseq_adaptive_quantile = 0.10
        Int min_features_nucseq_lower_bound = 100

        # Cluster the cells with Seurat. Ignored when cell_clusters_tsv is given.
        Boolean sc_cluster_cells = true
        # Your own cell clusters (cell_barcode <tab> cluster, header optional). Given, the
        # empty-droplet filter and Seurat are skipped and these clusters are used for the
        # per-cluster pseudobulk.
        File? cell_clusters_tsv

        # Empty-droplet filter (emptyDrops) before clustering. filter_seed is its Monte
        # Carlo seed, separate from Seurat's seed below.
        Boolean enable_filter_good_cells = true
        Float fdr_threshold = 0.01
        Int? lower_threshold
        Int filter_seed = 1

        # Seurat clustering
        Int min_cells = 10
        Int min_features = 1000
        Float percent_mt_max = 20.0
        String mt_pattern = "^(MT-|mt-|g:(chrM|MT|M):)"
        Int npcs = 12
        Float resolution = 0.6
        Int n_variable_features = 2000
        Int seed = 1

        # Reference annotation the gene symbols are taken from (gffcompare against the
        # run's gtf, or against annot_gtf in quant-only mode).
        File? ref_annot_gtf_source_gene_symbols

        # The rDNA mask LRAA uses for referenceGenome (output rdna_mask_bed), for the
        # differential site-usage utilities (util/sc/site_usage/, --rdna_mask_bed). One
        # small task (minimap2, about 1.5 min and 14 GB for GRCh38). Default settings only:
        # a run whose config_update changes the rdna_mask_* keys masks differently.
        Boolean emit_rdna_mask_bed = true

        # Build the cell matrices per contig shard, alongside quantification, and merge
        # them, instead of one single-threaded pass over the merged tracking file.
        # Measured on VILLAGE 2493-NPC (1.78 B tracking rows): the single pass took 12.48 h
        # at ~100 GiB, the shards 555 s at 3.29 GiB each plus a 0.72 h merge at 7.22 GiB,
        # identical output. Applies with scattering = "by_chromosome" only; "off" has no
        # shards and uses the library-wide build.
        Boolean sc_sparse_from_shards = true
        String sparseMatrixCsvEngine = "direct"
        Int sparseMatrixGzipLevel = 1
        # PROVISIONAL -- see LRAA-build_sparse_matrices_from_tracking.wdl.
        Int memoryGBbuildSparseMatrices = 64
        Int memoryGBFilterCells = 32
        Int memoryGBSeurat = 32
    }

    # Memory, one rule per shape of run.
    #
    #   whole genome, non-scattered  -> memoryGB_whole_genome,           32 GiB
    #   one chromosome shard         -> max(memoryGB_per_chromosome_shard (16 GiB),
    #                                       8 + 4 x GB of shard BAM held at once),
    #                                   capped at max_memoryGB_per_chromosome_shard;
    #                                   computed per shard inside the scatter below
    #
    # Stated HERE rather than derived downstream, because both of the formulas
    # this replaces got the relative sizing wrong. LRAA_runner_task self-sizes at 2
    # GiB/core, which is proportional to cpu and therefore INVERTED the two: the
    # whole-genome run asks for 5 cores and got 16 GiB while the largest shards ask for
    # max_cpu_per_chunked_shard (16) and got 32, backwards for a run that carries every
    # contig's work plus the whole library's serial phases. And the BAM-derived estimates
    # that used to sit here (1.5x the full BAM, floor 64) sized a chunked run off an input
    # whose size does not predict its peak. Both are gone from this workflow's calls; the
    # task keeps its own formula as the fallback for anyone calling
    # subwdls/LRAA_runner.wdl directly at an arbitrary cpu. The shard rule sizes from
    # the SHARD's BAM spread over its chunks instead -- what one shard holds at once,
    # which does track its peak.
    #
    # memoryGB and memoryGBPerWorkerScattered override the respective number.
    Int direct_memoryGB = select_first([memoryGB, memoryGB_whole_genome])

    # DERIVED, never asked for. The only caller-supplied splice-graph evidence this
    # workflow accepts is internal_bam_for_sg, which is already depth-normalized by
    # the caller (LRAA_quant_by_cluster.wdl normalizes, merges, normalizes again), so
    # normalizing it a second time would cap already-capped depth. The two were only
    # ever meaningful as a pair.
    Boolean no_norm = defined(internal_bam_for_sg)

    # region forces `off`: a region restriction and a genome-wide partition are two
    # ways of saying the same thing, and only the unscattered path passes --region
    # through to LRAA. Validated in validate_scattering rather than silently
    # overridden here, so a caller who asked for both is told.
    Boolean scatter_by_chromosome = (scattering == "by_chromosome")
    Boolean scatter_by_chunk = (scattering == "by_chunk")
    Boolean run_without_splitting = (scattering == "off")
    # LRAA's gene_body_counts: asked for directly, or by single-nucleus mode.
    Boolean gene_body_counts_run = gene_body_counts || (single_cell && sc_nucseq)
    # Per-shard single-cell matrices: asked for directly, or by single-cell mode when
    # the run is scattered by chromosome (the only mode that has contig shards).
    Boolean build_sc_shards_run = build_sc_sparse_shards || (single_cell && sc_sparse_from_shards && scatter_by_chromosome)
    # The post-merge alignment-mismapping filter task runs exactly when this holds.
    Boolean run_mismapping_filter = !quant_only && filter_mismappings
    String LRAA_output_suffix = if !defined(annot_gtf) && !quant_only then "LRAA.ref-free" else if defined(annot_gtf) && !quant_only then "LRAA.ref-guided" else "LRAA.quant-only"
    String LRAA_output_prefix = sample_id + "." + LRAA_output_suffix

    # Resolve the geometry sentinels ONCE, here, so every consumer below sees the
    # same answer and the subworkflows keep their existing Float? signatures --
    # nothing downstream and no other top-level WDL has to know a sentinel exists.
    #
    # An unset Float? is what makes LRAA_runner/LRAA_chunk_scatter omit the flag
    # entirely (`if defined(...)`), which is what lets LRAA apply its own config
    # default. Passing 0 through would instead render `--approx_MB_per_cut 0` and
    # ask for a cut every zero megabases.
    # `!= 0.0`, not `> 0`: a negative must reach LRAA so LRAA can refuse it. A
    # `> 0` test would quietly resolve -1 to "unset" and run DEFAULT geometry,
    # turning a typo in the arabidopsis row into a wrong-method run that looks
    # exactly like every other corpus's.
    if (approx_MB_per_cut != 0.0) {
        Float approx_MB_per_cut_set = approx_MB_per_cut
    }
    Float? approx_MB_per_cut_resolved = approx_MB_per_cut_set

    if (approx_MB_per_cut_wiggle_window != 0.0) {
        Float approx_MB_per_cut_wiggle_window_set = approx_MB_per_cut_wiggle_window
    }
    Float? approx_MB_per_cut_wiggle_window_resolved = approx_MB_per_cut_wiggle_window_set

    call validate_scattering {
        input:
            scattering = scattering,
            main_chromosomes = main_chromosomes,
            region_given = defined(region),
            chunk_plan_given = defined(internal_chunk_plan),
            no_chunk = no_chunk,
            docker = docker
    }

    # GATE. Every branch below is conditioned on the validator having produced its
    # output, which is what makes the refusals above actually prevent work.
    #
    # Without it the validator has no dependents, so Cromwell schedules it ALONGSIDE
    # the expensive tasks rather than in front of them: MEASURED on a deliberately
    # invalid run, chunk_scatter's make_chunks task started and 16 bams were
    # localized before the workflow failed. The refusals still failed the run, but
    # "runs before anything expensive" -- this task's own claim -- was untrue of all
    # of them: region+scattering, off+multiple-contigs and chunk_plan+off alike.
    #
    # Reading `checked` is the whole point; the comparison is incidental. WDL 1.0 has
    # no other way to order a task ahead of one that needs none of its outputs.
    Boolean inputs_validated = validate_scattering.checked != ""

    # The cap calibration, once, before any shard runs; every scattering mode below
    # takes effective_config_update_json.
    String config_update_given = select_first([config_update_json, ""])
    Boolean caller_set_cap_signature = sub(config_update_given, "TSS_cap_signature", "") != config_update_given
    if (inputs_validated && !quant_only && run_TSS_cap_calibration && !caller_set_cap_signature) {
        call calibrate_TSS_cap_signature as cap_calibration {
            input:
                sample_id = sample_id,
                inputBAM = inputBAM,
                referenceGenome = referenceGenome,
                config_update_json = config_update_json,
                precomputed_calibration_json = internal_cap_calibration_json,
                docker = docker,
        }
    }
    String? effective_config_update_json = if (defined(cap_calibration.merged_config_json)) then cap_calibration.merged_config_json else config_update_json

    if (inputs_validated && scatter_by_chunk) {
        call ChunkScatter.LRAA_chunk_scatter as chunk_scatter {
            input:
                sample_id = sample_id,
                referenceGenome = referenceGenome,
                inputBAM = inputBAM,
                annot_gtf = annot_gtf,
                bam_for_sg = internal_bam_for_sg,
                bam_for_sg_index = internal_bam_for_sg_index,
                bam_for_priors = internal_bam_for_priors,
                bam_for_priors_index = internal_bam_for_priors_index,
                chunk_plan = internal_chunk_plan,
                main_chromosomes = main_chromosomes,
                oversimplify = oversimplify,
                polyA_known = polyA_known,
                no_weight_reads_by_3prime_agreement = no_weight_reads_by_3prime_agreement,
                config_update_json = effective_config_update_json,
                gene_body_counts = gene_body_counts_run,
                # count_only_immune_genes / organism are not forwarded: the standalone
                # chunk pipeline cannot count the genes it would mask (ChunkedRun
                # refuses the mode), and validate_scattering rejects by_chunk anyway.
                quant_only = quant_only,
                HiFi = HiFi,
                min_mapping_quality = min_mapping_quality,
                min_mapping_quality_for_final_quant = min_mapping_quality_for_final_quant,
                approx_MB_per_cut = approx_MB_per_cut_resolved,
                approx_MB_per_cut_wiggle_window = approx_MB_per_cut_wiggle_window_resolved,
                cell_list = cell_list,
                cell_barcode_tag = cell_barcode_tag,
                read_umi_tag = read_umi_tag,
                stream_reads = stream_reads,
                rescue_unassigned_reads_via_transcriptome_alignment = rescue_unassigned_reads_via_transcriptome_alignment,
                num_total_reads = num_total_reads,
                chunkPreemptible = chunkPreemptible,
                # Without these six the by_chunk path was UNREACHABLE for sizing:
                # cpu/memoryGB stopped at this workflow, so every caller got the
                # subworkflow's defaults whatever it passed. On a 16-core box that
                # meant make_chunks asking 16 cpu and each of ~300 leaves 16 GiB,
                # and a run sitting in "no suitable node" until something else
                # finished. Deliberately NOT wired to this workflow's own
                # cpu/memoryGB: those size a whole-chromosome shard, which is the
                # wrong shape for a 10 Mb chunk. Unset means the measured defaults
                # in subwdls/LRAA_chunk_scatter.wdl.
                makeChunksCpu = chunkMakeChunksCpu,
                makeChunksMemoryGB = chunkMakeChunksMemoryGB,
                chunkCpu = chunkCpu,
                chunkMemoryGB = chunkMemoryGB,
                mergeCpu = chunkMergeCpu,
                mergeMemoryGB = chunkMergeMemoryGB,
                docker = docker
        }
    }

    if (inputs_validated && scatter_by_chromosome) {

        if (!defined(num_total_reads)) {
            call count_bam {
                input:
                    bam = inputBAM,
                    samtools_threads = countBamThreads,
                    docker = docker
            }
        }

        # Unset main_chromosomes means "every contig the fasta and the bam agree
        # on", derived rather than left empty -- an empty list would partition
        # nothing.
        if (main_chromosomes == "") {
            call derive_contigs {
                input:
                    referenceGenome = referenceGenome,
                    inputBAM = inputBAM,
                    docker = docker
            }
        }
        String chromosomes_to_partition = if (main_chromosomes != "")
            then main_chromosomes
            else select_first([derive_contigs.contigs])

        Int scatter_num_total_reads = select_first([num_total_reads, count_bam.count])

        
        ## Split inputs by main chromosomes
        
        call PartByChr.partition_by_chromosome as splitByChr {
            input:
                inputBAM = inputBAM,
                bam_for_sg = internal_bam_for_sg,
                genome_fasta = referenceGenome,
                annot_gtf = annot_gtf,
                chromosomes_want_partitioned = chromosomes_to_partition,
                docker = docker,
                # MEASURED on 58.3 M mapped reads across 12 contigs at -@ 4: wall
                # 2:02 at 1 worker, 1:13 at 2, 0:56 at 4, 0:57 at 6 -- so 2.19x and
                # the knee is 4. Peak RSS was flat across all of them.
                #
                # Left at 1 anyway, deliberately. cpu is derived from this
                # (workers * (samtools_extra_threads + 1) + 2), so 4 reserves 22
                # cores, and this same subworkflow runs once per cluster -- 14 to 32
                # times in a single-cell run, seconds of work each -- where a
                # 22-core reservation cannot be placed until the box drains. That is
                # the exact regression that cut this task's cpu to 5.
                #
                # Raise it for the ONE whole-genome partition that precedes all shard
                # work: on a 188 GB library that step ran 27+ minutes single-cored on
                # an idle 28-core box. 4 is the measured knee; going past it buys
                # nothing.
                partition_workers = partition_workers,
            }
     
                  
        Int num_chromosomes = length(splitByChr.chromosomeBAMs)

        scatter (contig_index in range(num_chromosomes)) {
            String contig_name = basename(splitByChr.chromosomeBAMs[contig_index], ".bam")

            # Chunk-count ESTIMATE for THIS shard, from its own contig length -- not a
            # second scatter, not a re-read of the BAM. chromosomeFASTAs is already
            # materialised by splitByChr above, and a FASTA's byte size is sequence length
            # plus a header line and one newline per wrapped row, so this reads a few bytes
            # high rather than low. That is the SAFE direction: the true placed-cut count
            # (util/misc/select_contig_cut_points.py) can only be <= this estimate, because
            # annotation-blocked or too-short targets are declined or tail-merged AWAY, never
            # added, so a request sized off this ceiling never under-provisions a shard that
            # turns out to need more cores than guessed.
            #
            # Memory is computed further below, from this shard's BAM size and chunk
            # concurrency rather than its contig length.
            Float shard_contig_length_bp = size(splitByChr.chromosomeFASTAs[contig_index], "B")
            # MUST read the RESOLVED optional, not the raw input: the raw input is
            # now a non-optional sentinel, so select_first would hand back 0 and
            # the division below would be by zero.
            Float effective_approx_mb_per_cut = select_first([approx_MB_per_cut_resolved, 10.0])
            Int shard_chunks_estimate = ceil(shard_contig_length_bp / (effective_approx_mb_per_cut * 1000000.0))
            Int shard_chunks_estimate_floored = if shard_chunks_estimate < 1 then 1 else shard_chunks_estimate
            Int shard_cpu_computed = if shard_chunks_estimate_floored > max_cpu_per_chunked_shard
                then max_cpu_per_chunked_shard
                else shard_chunks_estimate_floored
            Int shard_cpu = select_first([cpuScattered, shard_cpu_computed])

            # MEMORY from the reads this shard holds at once: its BAM bytes, spread over
            # its estimated chunks, times how many chunks run concurrently (bounded by
            # its cpu). A one-chunk contig (chrM) therefore holds its whole BAM. The
            # chunk count is the same ceiling estimate as above, so a shard whose cuts
            # are declined holds MORE per chunk than this assumes; the floor and the
            # ~1.4x-over-measured slope absorb that for ordinary contigs, and the one-chunk
            # case is exact. Reads are assumed evenly spread across chunks.
            Float shard_bam_gb = size(splitByChr.chromosomeBAMs[contig_index], "GB")
            Int shard_concurrent_chunks = if shard_cpu < shard_chunks_estimate_floored
                then shard_cpu
                else shard_chunks_estimate_floored
            Float shard_inflight_bam_gb = shard_bam_gb * shard_concurrent_chunks / shard_chunks_estimate_floored
            Int shard_memoryGB_by_reads = ceil(memoryGB_base_per_chromosome_shard + memoryGB_per_inflight_bam_GB * shard_inflight_bam_gb)
            Int shard_memoryGB_floored = if shard_memoryGB_by_reads < memoryGB_per_chromosome_shard
                then memoryGB_per_chromosome_shard
                else shard_memoryGB_by_reads
            Int shard_memoryGB_computed = if shard_memoryGB_floored > max_memoryGB_per_chromosome_shard
                then max_memoryGB_per_chromosome_shard
                else shard_memoryGB_floored
            # Run LRAA separately per chromosome  
            call LRAA_runner.LRAA_runner as LRAA_scatter {
                input:
                    sample_id = sample_id,
                    shardno = contig_index,
                    inputBAM = splitByChr.chromosomeBAMs[contig_index],
                    bam_for_sg = if defined(internal_bam_for_sg) then select_first([splitByChr.chromosomeBAMsForSG])[contig_index] else internal_bam_for_sg,
                    # NOT partitioned per contig, unlike bam_for_sg above:
                    # subwdls/Partition_data_by_chromosome.wdl slices --bam and the sg
                    # bam, and this shard is a full LRAA invocation restricted with
                    # --contig, so it reads only this contig's reads out of the
                    # whole-genome priors bam and its own chunking slices the rest. The
                    # cost is localizing one per-cluster NORMALIZED bam per shard --
                    # small next to the library, and paying it here keeps the partition
                    # subworkflow's surface unchanged.
                    bam_for_priors = internal_bam_for_priors,
                    # Same shared geometry the by_chunk branch gets. This shard chunks
                    # its contig internally, so without the plan it would select cuts
                    # from THIS cluster's reads and slice bam_for_sg above at its own
                    # boundaries -- per-cluster geometry, which is the defect the plan
                    # removes.
                    chunk_plan = internal_chunk_plan,
                    genome_fasta = splitByChr.chromosomeFASTAs[contig_index],
                    # Only when an annotation was actually supplied. splitByChr
                    # emits a per-contig gtf for EVERY contig regardless: with no
                    # annotation, partition_data_by_chromosome still opens one file
                    # per chromosome and writes "# no gtf records" into it, so this
                    # used to hand every de novo shard a 17-byte file as a real
                    # --gtf. That argument disqualified all three oversimplify arms
                    # at once and chrM was assembled -- 75 multi-exon models on
                    # 16,569 unspliced bases in a production run. LRAA now treats an
                    # empty transcript set as no annotation, so this is the second
                    # half of that fix: stop sending an argument that means nothing.
                    # The else branch is the workflow's own undefined File?, which is
                    # how an optional is left unset without a None literal.
                    annot_gtf = if defined(annot_gtf)
                                then splitByChr.chromosomeGTFs[contig_index]
                                else annot_gtf,
                    oversimplify = oversimplify,
                    polyA_known = polyA_known,
                    contig = contig_name,
                    num_total_reads = scatter_num_total_reads,
                    cell_list = cell_list,
                    min_per_id = min_per_id,
                    quant_only = quant_only,
                    HiFi = HiFi,
                    no_norm = no_norm,
                    no_EM = no_EM,
                    no_weight_reads_by_3prime_agreement = no_weight_reads_by_3prime_agreement,
                    config_update_json = effective_config_update_json,
                    gene_body_counts = gene_body_counts_run,
                    count_only_immune_genes = count_only_immune_genes,
                    count_only_genes_gtf = count_only_genes_gtf,
                    organism = organism,
                    retain_normalized_splice_graph_bam = retain_normalized_splice_graph_bam,
                    rescue_unassigned_reads_via_transcriptome_alignment = rescue_unassigned_reads_via_transcriptome_alignment,
                    cell_barcode_tag = cell_barcode_tag,
                    read_umi_tag = read_umi_tag,
                    approx_MB_per_cut = approx_MB_per_cut_resolved,
                    approx_MB_per_cut_wiggle_window = approx_MB_per_cut_wiggle_window_resolved,
                    chunk_by_strand = chunk_by_strand,
                    no_chunk = no_chunk,
                    stream_reads = stream_reads,
                    cpu = shard_cpu,  # explicit cpuScattered, else per-shard estimate above
                    min_mapping_quality = min_mapping_quality,
                    min_mapping_quality_for_final_quant = min_mapping_quality_for_final_quant,
                    docker = docker,
                    memoryGB = select_first([memoryGBPerWorkerScattered, shard_memoryGB_computed]),  # explicit override, else read-based estimate above
                    diskSizeGB = diskSizeGB
            }

            # Inside the scatter, so this shard's matrices are built as soon as
            # this shard's quantification finishes and overlap the other shards
            # still running. Gathering the tracking files first and scattering
            # again would put a barrier here and lose exactly that.
            #
            # Only when the alignment-mismapping filter will NOT run (quant_only, or
            # filter_mismappings = false). When it runs, it removes isoforms from the
            # merged model set and re-splits their reads in the tracking, so the shard
            # matrices are built after it instead (sc_shard_sparse_filtered below),
            # each from its shard tracking corrected the same way.
            if (build_sc_shards_run && !run_mismapping_filter) {
                call BuildMatrices.sc_build_shard_sparse as sc_shard_sparse {
                    input:
                        shard_name = "shard_" + contig_index,
                        tracking_file = LRAA_scatter.LRAA_quant_tracking,
                        docker = docker_sc,
                        memoryGB = memoryGBscShardSparse
                }
            }
        }

        # Always merge quant outputs regardless of quant_only
        call mergeQuantResults {
            input:
                quantExprFiles = LRAA_scatter.LRAA_quant_expr,
                quantTrackingFiles = LRAA_scatter.LRAA_quant_tracking,
                outputFilePrefix = LRAA_output_prefix,
                docker = docker,
        }

        call mergeReadAssignmentSummaries {
            input:
                summaryFiles = select_all(LRAA_scatter.LRAA_read_assignment_summary),
                outputFilePrefix = LRAA_output_prefix,
                docker = docker
        }

        # One sidecar per shard; a read belongs to one contig, so they concatenate.
        # The task refuses a shard set with any sidecar missing.
        if (gene_body_counts_run) {
            call mergeGeneBodyTracking {
                input:
                    geneBodyTrackingFiles = select_all(LRAA_scatter.LRAA_gene_body_tracking),
                    numShards = num_chromosomes,
                    outputFilePrefix = LRAA_output_prefix,
                    docker = docker
            }
        }

        # Only merge GTFs when not in quant-only mode
        if (!quant_only) {
            call merge_GTFs {
                input:
                    gtfFiles = select_all(LRAA_scatter.LRAA_gtf),
                    outputFilePrefix = LRAA_output_prefix,
                    docker = docker,
            }
        }
    }

    if (inputs_validated && run_without_splitting) {
            
        # main_chromosomes is a contig FILTER in every mode (see its declaration),
        # and off's only representation of one is LRAA's own --contig -- which
        # subwdls/LRAA_runner.wdl has always declared, forwarded to its task and
        # emitted. It simply was never connected here, so the input VALIDATED --
        # validate_scattering below deliberately accepts exactly one name with
        # scattering=off rather than refusing it -- and was then dropped, and
        # scattering=off with main_chromosomes="chr21" processed the whole genome
        # while reporting nothing amiss.
        #
        # A nested declaration rather than a ternary because an empty filter must
        # leave off unrestricted and WDL 1.0 has no None to select: a declaration
        # inside a false conditional is the only undefined String? it can produce.
        #
        # SUPPRESSED when region is set, mirroring the precedence LRAA already
        # applies internally: --region names its own contig and narrows within it,
        # so a region on one contig plus a --contig naming another would agree on
        # nothing and quantify nothing. region requires scattering=off, so this is
        # the one mode where the pair is reachable at all.
        if (main_chromosomes != "" && !defined(region)) {
            String direct_contig = main_chromosomes
        }

        call LRAA_runner.LRAA_runner as LRAA_direct {
            input:
                sample_id = sample_id,
                inputBAM = inputBAM,
                bam_for_sg = internal_bam_for_sg,
                bam_for_priors = internal_bam_for_priors,
                genome_fasta = referenceGenome,
                annot_gtf = annot_gtf,
                region = region,
                contig = direct_contig,
                oversimplify = oversimplify,
                polyA_known = polyA_known,
                min_per_id = min_per_id,
                quant_only = quant_only,
                HiFi = HiFi,
                no_norm = no_norm,
                no_EM = no_EM,
                no_weight_reads_by_3prime_agreement = no_weight_reads_by_3prime_agreement,
                config_update_json = effective_config_update_json,
                gene_body_counts = gene_body_counts_run,
                count_only_immune_genes = count_only_immune_genes,
                count_only_genes_gtf = count_only_genes_gtf,
                organism = organism,
                retain_normalized_splice_graph_bam = retain_normalized_splice_graph_bam,
                rescue_unassigned_reads_via_transcriptome_alignment = rescue_unassigned_reads_via_transcriptome_alignment,
                cell_barcode_tag = cell_barcode_tag,
                read_umi_tag = read_umi_tag,
                approx_MB_per_cut = approx_MB_per_cut_resolved,
                approx_MB_per_cut_wiggle_window = approx_MB_per_cut_wiggle_window_resolved,
                chunk_by_strand = chunk_by_strand,
                no_chunk = no_chunk,
                stream_reads = stream_reads,
                cpu = cpu,
                num_total_reads = num_total_reads,
                cell_list = cell_list,
                min_mapping_quality = min_mapping_quality,
                min_mapping_quality_for_final_quant = min_mapping_quality_for_final_quant,
                docker = docker,
                memoryGB = direct_memoryGB,  # memoryGB_whole_genome, 32 GiB
                diskSizeGB = diskSizeGB
        }

    }
    
    # THE CUT GEOMETRY THIS RUN CHOSE, gathered into one shared plan.
    #
    # All three scattering modes produce it, from the same file format:
    #
    #   by_chromosome   one shard_cut_plan.json per chromosome shard, each holding
    #                   its own contig -- the case the gather exists for.
    #   off             one whole-genome invocation, so one file already covering
    #                   every contig. Gathered anyway rather than passed through,
    #                   so one output shape is produced by one code path and a
    #                   consumer never has to ask which mode wrote its plan.
    #   by_chunk        make_chunks already writes exactly this file, as its leaf
    #                   plan; the gather restates it as GEOMETRY ONLY, dropping the
    #                   chunk directories and the denominator that belong to the
    #                   run that built them.
    #
    # NOT SET UP WHEN internal_chunk_plan WAS SUPPLIED, and this is a cost decision
    # as much as a semantic one. A supplied plan REPLACES selection in every shard,
    # so gathering afterwards returns a copy of the file the caller already holds --
    # and a caller that runs this workflow once per cluster (LRAA_quant_by_cluster.wdl)
    # would get one copy per call. The value here is the case where NO plan
    # was supplied and the run picked its own cuts, which until now could not be
    # handed to anything.
    #
    # Also not set up when no shard placed a cut to record: no_chunk=true, where
    # LRAA never enters the chunked driver. In both cases the output below is null.
    Array[File] shardCutPlans = flatten([
        select_all(select_first([LRAA_scatter.LRAA_shard_cut_plan, []])),
        select_all([LRAA_direct.LRAA_shard_cut_plan]),
        select_all([chunk_scatter.chunkPlan])
    ])

    if (!defined(internal_chunk_plan) && length(shardCutPlans) > 0) {
        call gather_shard_cut_plans {
            input:
                shardCutPlans = shardCutPlans,
                outputFilePrefix = LRAA_output_prefix,
                docker = docker
        }
    }

    # Whole-genome alignment-mismapping filter (v0.40.0). ONE post-merge task on
    # the merged genome-wide gtf + quant -- the three scattering arms have already
    # converged on a single gtf + quant here, which is the whole-genome scale this
    # filter requires and cannot get per shard (the per-shard LRAA runs pass
    # --no_filter_mismappings). Runs before splice collapse so the collapse and the
    # mergedGTF/mergedQuantExpr outputs describe the FILTERED model set. Discovery
    # only; requires referenceGenome for cDNA extraction.
    #
    # It also corrects the merged read tracking (and the gene-body sidecar): rows of
    # removed isoforms are dropped, reads they shared are re-split over the read's
    # surviving isoforms, reads with only removed isoforms become unassigned, and the
    # quant.expr rows of the affected genes are recomputed from the corrected tracking
    # (pylib/MismapTrackingResplit.py; LRAA config mismap_resplit_tracking). So the gtf,
    # quant.expr, tracking and the single-cell matrices built from it all agree.
    if (run_mismapping_filter) {
        call alignment_mismapping_filter {
            input:
                lraaGtf = select_first([chunk_scatter.mergedGTF, merge_GTFs.mergedGtfFile, LRAA_direct.LRAA_gtf]),
                lraaQuantExpr = select_first([chunk_scatter.mergedQuantExpr, mergeQuantResults.mergedQuantExprFile, LRAA_direct.LRAA_quant_expr]),
                lraaQuantTracking = select_first([chunk_scatter.mergedQuantTracking, mergeQuantResults.mergedQuantTrackingFile, LRAA_direct.LRAA_quant_tracking]),
                lraaGeneBodyTracking = gene_body_tracking_merged,
                referenceGenome = referenceGenome,
                outputFilePrefix = LRAA_output_prefix,
                oversimplify = oversimplify,
                config_update_json = effective_config_update_json,
                docker = docker
        }

        # Single-cell shard matrices when the filter runs: one per contig shard, as in
        # the scatter above, but from that shard's tracking with the filter's removals
        # applied (util/apply_mismapping_filter_to_tracking.py, the same per-read
        # correction as the merged tracking's; a read's rows all lie in one contig
        # shard). Built here rather than corrected at the matrix merge: the shard
        # matrices are cell x isoform sums, so a re-split read can no longer be found
        # in them. Costs the overlap with quantification (~555 s per shard measured
        # on VILLAGE, the shards in parallel).
        if (build_sc_shards_run && scatter_by_chromosome) {
            Array[File] shard_trackings_for_sc = select_first([LRAA_scatter.LRAA_quant_tracking])
            scatter (shard_i in range(length(shard_trackings_for_sc))) {
                call BuildMatrices.sc_build_shard_sparse as sc_shard_sparse_filtered {
                    input:
                        shard_name = "shard_" + shard_i,
                        tracking_file = shard_trackings_for_sc[shard_i],
                        mismapping_filter_log = alignment_mismapping_filter.filterLog,
                        docker = docker_sc,
                        memoryGB = memoryGBscShardSparse
                }
            }
        }
    }

    # ONE collapse, on whichever producer made the final gtf. Doing it per shard would
    # make N partial answers needing their own merge; the three arms already converge on
    # a single gtf here, so this is the one place that sees the whole model set.
    # Skipped in quant-only, which produces no gtf to collapse. Prefers the
    # mismapping-filtered gtf when the filter ran.
    if (!quant_only && emit_splice_pattern_collapse) {
        call splice_pattern_collapse {
            input:
                lraaGtf = select_first([alignment_mismapping_filter.filteredGtf, chunk_scatter.mergedGTF, merge_GTFs.mergedGtfFile, LRAA_direct.LRAA_gtf]),
                outputFilePrefix = LRAA_output_prefix,
                docker = docker
        }
    }

    # Three producers, as for the tracking file. select_first so that a run asked for
    # gene-body counts that comes back without them fails here, not downstream.
    if (gene_body_counts_run) {
        File gene_body_tracking_merged = select_first([chunk_scatter.mergedGeneBodyTracking, mergeGeneBodyTracking.mergedGeneBodyTrackingFile, LRAA_direct.LRAA_gene_body_tracking])
    }

    # The run's final products, declared here so the single-cell block below and the
    # output section use the same values. Three producers, so each names all of them:
    # by_chunk merges inside its subworkflow, by_chromosome merges here, off produces
    # directly. The quant.expr and gtf prefer the mismapping-filtered outputs when the
    # filter ran (it drops the removed rows and renormalizes TPM to 1e6, so it is a
    # complete replacement for the merged quant -- no requant needed).
    File final_quant_expr = select_first([alignment_mismapping_filter.filteredQuantExpr, chunk_scatter.mergedQuantExpr, mergeQuantResults.mergedQuantExprFile, LRAA_direct.LRAA_quant_expr])
    # The tracking (and gene-body sidecar) are the filter's corrected copies when it ran:
    # rows of removed isoforms dropped, their shared reads re-split over the survivors.
    File final_quant_tracking = select_first([alignment_mismapping_filter.filteredQuantTracking, chunk_scatter.mergedQuantTracking, mergeQuantResults.mergedQuantTrackingFile, LRAA_direct.LRAA_quant_tracking])
    File? final_gene_body_tracking = if defined(alignment_mismapping_filter.filteredGeneBodyTracking) then alignment_mismapping_filter.filteredGeneBodyTracking else gene_body_tracking_merged
    File? final_gtf = if (!quant_only) then select_first([alignment_mismapping_filter.filteredGtf, chunk_scatter.mergedGTF, merge_GTFs.mergedGtfFile, LRAA_direct.LRAA_gtf]) else LRAA_direct.LRAA_gtf
    # In-scatter shard matrices when the filter doesn't run, post-filter ones when it does.
    Array[File] final_sc_shard_sparse = flatten([
        select_all(select_first([sc_shard_sparse.shard_sparse_tar, []])),
        select_first([sc_shard_sparse_filtered.shard_sparse_tar, []])
    ])

    # ===== Single-cell mode: everything after the LRAA run =====
    if (single_cell) {

        # 1) Cell x feature matrices: a streaming merge of the per-contig shard matrices
        # built alongside quantification, else one pass over the merged tracking.
        # shared_features stays false: one LRAA run, so features partition across
        # contigs and a feature in two shards is an error worth hearing about.
        if (build_sc_shards_run) {
            call BuildMatrices.merge_sc_shard_sparse as sc_merge_shard_sparse {
                input:
                    sample_id = sample_id,
                    shard_sparse_tars = final_sc_shard_sparse,
                    docker = docker_sc,
                    gzip_level = sparseMatrixGzipLevel,
                    shared_features = false
            }
        }
        if (!build_sc_shards_run) {
            call BuildMatrices.sc_build_sparse_matrices_from_tracking as sc_build_sparse_from_tracking {
                input:
                    sample_id = sample_id,
                    tracking_file = final_quant_tracking,
                    docker = docker_sc,
                    memoryGB = memoryGBbuildSparseMatrices,
                    csv_engine = sparseMatrixCsvEngine,
                    gzip_level = sparseMatrixGzipLevel
            }
        }
        File sc_gene_tgz = select_first([sc_merge_shard_sparse.gene_sparse_dir_tgz, sc_build_sparse_from_tracking.gene_sparse_dir_tgz])
        File sc_isoform_tgz = select_first([sc_merge_shard_sparse.isoform_sparse_dir_tgz, sc_build_sparse_from_tracking.isoform_sparse_dir_tgz])
        File sc_splice_tgz = select_first([sc_merge_shard_sparse.splice_pattern_sparse_dir_tgz, sc_build_sparse_from_tracking.splice_pattern_sparse_dir_tgz])
        File sc_mapping = select_first([sc_merge_shard_sparse.mapping_file, sc_build_sparse_from_tracking.mapping_file])

        # Single-nucleus gene-body matrices, from the merged gene-body sidecar.
        if (sc_nucseq) {
            call BuildMatrices.sc_build_gene_body_sparse as sc_build_gene_body {
                input:
                    sample_id = sample_id,
                    gene_body_tracking = select_first([final_gene_body_tracking]),
                    docker = docker_sc,
                    memoryGB = memoryGBbuildSparseMatrices,
                    gzip_level = sparseMatrixGzipLevel
            }
        }

        # The run's read-assignment accounting as a readable table (one invocation, so
        # no all-clusters row).
        if (defined(mergeReadAssignmentSummaries.mergedSummaryFile) || defined(chunk_scatter.mergedReadAssignmentSummary) || defined(LRAA_direct.LRAA_read_assignment_summary)) {
            call SCTasks.collate_read_assignment_summaries as sc_collate_read_assignment_summary {
                input:
                    summaryFiles = [select_first([chunk_scatter.mergedReadAssignmentSummary, LRAA_direct.LRAA_read_assignment_summary, mergeReadAssignmentSummaries.mergedSummaryFile])],
                    clusterIds = ["pseudobulk"],
                    emitAllClusters = false,
                    outputFilePrefix = LRAA_output_prefix,
                    # normalized over the whole bam in one pass
                    population = "pooled_thinned",
                    docker = docker
            }
        }

        # 2) Cells and clusters, unless the caller supplied clusters.
        Boolean sc_run_clustering = !defined(cell_clusters_tsv) && sc_cluster_cells
        if (!defined(cell_clusters_tsv) && enable_filter_good_cells) {
            call SCTasks.run_filter_good_cells as sc_filter_good_cells {
                input:
                    gene_sparse_tar_gz = sc_gene_tgz,
                    isoform_sparse_tar_gz = sc_isoform_tgz,
                    splice_pattern_sparse_tar_gz = sc_splice_tgz,
                    # nucseq: cells are called on gene_full
                    gene_full_sparse_tar_gz = sc_build_gene_body.gene_full_sparse_dir_tgz,
                    output_prefix = sample_id + ".genes.filtered",
                    docker = docker_sc,
                    memoryGB = memoryGBFilterCells,
                    fdr_threshold = fdr_threshold,
                    lower_threshold = lower_threshold,
                    seed = filter_seed
            }
        }

        if (sc_run_clustering) {
            # gene_full in single-nucleus mode, else the gene matrix; filtered if the
            # filter ran
            File sc_gene_sparse_for_clustering = if sc_nucseq
                then select_first([sc_filter_good_cells.filtered_gene_full_sparse_tar_gz, sc_build_gene_body.gene_full_sparse_dir_tgz])
                else select_first([sc_filter_good_cells.filtered_gene_sparse_tar_gz, sc_gene_tgz])
            call SCTasks.run_seurat_from_gene_sparseM as sc_seurat {
                input:
                    gene_sparse_tar_gz = sc_gene_sparse_for_clustering,
                    output_prefix = sample_id + ".genes",
                    docker = docker_sc,
                    memoryGB = memoryGBSeurat,
                    min_cells = min_cells,
                    min_features = if sc_nucseq then min_features_nucseq else min_features,
                    percent_mt_max = percent_mt_max,
                    mt_pattern = mt_pattern,
                    npcs = npcs,
                    resolution = resolution,
                    n_variable_features = n_variable_features,
                    seed = seed,
                    nucseq = sc_nucseq,
                    gene_spans_gtf = if quant_only then annot_gtf else final_gtf,
                    adaptive_min_features = sc_nucseq && enable_filter_good_cells,
                    min_features_min_passing_cells = min_features_nucseq_min_passing_cells,
                    min_features_min_passing_frac = min_features_nucseq_min_passing_frac,
                    min_features_adaptive_quantile = min_features_nucseq_adaptive_quantile,
                    min_features_lower_bound = min_features_nucseq_lower_bound
            }
        }

        File? sc_cell_clusters = if defined(cell_clusters_tsv) then cell_clusters_tsv else sc_seurat.cluster_assignments_tsv

        # 3) Per-cluster pseudobulk: the run's quant summed over each cluster's cells (no
        # EM per cluster; util/sc/tracking_to_cluster_pseudobulk_exprs.py). The filter's
        # corrected tracking has no rows of the isoforms it removed; the filter log is passed
        # anyway, so a run with mismap_resplit_tracking off skips those rows too.
        if (defined(sc_cell_clusters)) {
            call SCTasks.split_pooled_quant_by_cluster as sc_split_quant_by_cluster {
                input:
                    sample_id = sample_id,
                    quant_tracking = final_quant_tracking,
                    quant_expr = final_quant_expr,
                    cell_clusters_info = select_first([sc_cell_clusters]),
                    exclude_transcripts = alignment_mismapping_filter.filterLog,
                    docker = docker
            }
            call SCTasks.LRAA_tar_outputs as sc_tar_cluster_exprs {
                input:
                    tar_directory_name = sample_id + ".LRAA.cluster_quant.EXPRs",
                    input_files = sc_split_quant_by_cluster.cluster_quant_exprs,
                    docker = docker
            }
            call SCTasks.build_cluster_pseudobulk_matrices as sc_cluster_pseudobulk {
                input:
                    sample_id = sample_id,
                    quant_expr_files = sc_split_quant_by_cluster.cluster_quant_exprs,
                    docker = docker
            }
        }

        # 4) Gene symbols, on the filtered matrices when the filter ran, else on the
        # unfiltered ones. In quant-only mode the features are named from the gtf they
        # were quantified against: when it carries LRAA ids rather than reference ids,
        # only gffcompare against the reference can name them.
        if (defined(ref_annot_gtf_source_gene_symbols)) {
            File? sc_gtf_for_symbols = if quant_only then annot_gtf else final_gtf
            if (defined(sc_gtf_for_symbols)) {
                call SCTasks.run_gffcompare as sc_gffcompare {
                    input:
                        sample_id = sample_id,
                        reference_gtf = select_first([ref_annot_gtf_source_gene_symbols]),
                        query_gtf = select_first([sc_gtf_for_symbols]),
                        docker = docker
                }
            }
            call SCTasks.incorporate_gene_symbols_sc as sc_gene_symbols {
                input:
                    sample_id = sample_id,
                    reference_gtf = select_first([ref_annot_gtf_source_gene_symbols]),
                    final_gtf = sc_gtf_for_symbols,
                    gene_sparse_tar_gz = select_first([sc_filter_good_cells.filtered_gene_sparse_tar_gz, sc_gene_tgz]),
                    isoform_sparse_tar_gz = select_first([sc_filter_good_cells.filtered_isoform_sparse_tar_gz, sc_isoform_tgz]),
                    splice_pattern_sparse_tar_gz = select_first([sc_filter_good_cells.filtered_splice_pattern_sparse_tar_gz, sc_splice_tgz]),
                    # gene-body matrices (sc_nucseq), unfiltered; the filtered gene_full
                    # that clustering used is its own output
                    gene_full_sparse_tar_gz = sc_build_gene_body.gene_full_sparse_dir_tgz,
                    gene_spliced_sparse_tar_gz = sc_build_gene_body.gene_spliced_sparse_dir_tgz,
                    gene_unspliced_sparse_tar_gz = sc_build_gene_body.gene_unspliced_sparse_dir_tgz,
                    gene_ambiguous_sparse_tar_gz = sc_build_gene_body.gene_ambiguous_sparse_dir_tgz,
                    id_mappings_tsv = sc_mapping,
                    gffcompare_tracking = sc_gffcompare.tracking,
                    docker = docker
            }
        }

        # 5) The rDNA mask bed
        if (emit_rdna_mask_bed) {
            call SCTasks.build_rdna_mask_bed as sc_rdna_mask_bed {
                input:
                    genome = referenceGenome,
                    organism = organism,
                    docker = docker
            }
        }
    }

    output {
    # TSS cap calibration: the decision's config keys (for sibling runs of the same
    # library) and its report: decision and statistics, per-peak capped-fraction
    # histogram, its plot, and the scan behind it.
    String? capCalibrationJson = cap_calibration.calibration_json
    Array[File] capCalibrationReport = select_first([cap_calibration.report_files, []])
    # See the declarations above the single-cell block for which producer each comes from.
    File mergedQuantExpr = final_quant_expr
    File mergedQuantTracking = final_quant_tracking
    # The tracking is the mismapping filter's corrected one when the filter ran: rows
    # of removed isoforms dropped and their shared reads re-split over the survivors.
    # gene_body_counts (or sc_nucseq) only: <prefix>.quant.gene_body.tracking.gz, one
    # row per (read, gene) of the same pass that wrote mergedQuantTracking. When the
    # mismapping filter ran, its source=isoform rows carry the same re-split.
    File? mergedGeneBodyTracking = final_gene_body_tracking
    File? mergedGTF = final_gtf
    File? mismappingFilterLog = alignment_mismapping_filter.filterLog
    # by_chunk has no per-SHARD summaries to surface: its units are chunks, and
    # stage 6 merges them inside the subworkflow. The merged table is the one
    # below, and it is the artifact single-cell consumes.
    Array[File] shardReadAssignmentSummaries = if (run_without_splitting) then select_all([LRAA_direct.LRAA_read_assignment_summary]) else select_all(select_first([LRAA_scatter.LRAA_read_assignment_summary, []]))
    File? mergedReadAssignmentSummary = if (scatter_by_chunk) then chunk_scatter.mergedReadAssignmentSummary else if (run_without_splitting) then LRAA_direct.LRAA_read_assignment_summary else mergeReadAssignmentSummaries.mergedSummaryFile
    # The depth-normalized BAM(s) the splice graph -- and therefore isoform identification --
    # was built from. Quantification does not use these; it runs against the unnormalized quant
    # BAM. Empty when internal_bam_for_sg was supplied, since that is already normalized
    # and no second normalization runs. Scattered runs normalize each chromosome shard separately,
    # so this is one BAM per shard rather than one whole-genome BAM. EMPTY in by_chunk: the
    # normalization there is per UNIT inside a chunk, and surfacing those is a separate change.
    Array[File] normalizedSpliceGraphBams = if (run_without_splitting) then select_all([LRAA_direct.LRAA_normalized_splice_graph_bam]) else select_all(select_first([LRAA_scatter.LRAA_normalized_splice_graph_bam, []]))
    Array[File] normalizedSpliceGraphBais = if (run_without_splitting) then select_all([LRAA_direct.LRAA_normalized_splice_graph_bai]) else select_all(select_first([LRAA_scatter.LRAA_normalized_splice_graph_bai, []]))
    # One per shard: the chunk manifests and per-chunk timings. Populated by the
    # two modes that run a chunked LRAA per task; by_chunk reports its partition
    # through chunkPlan and chunkLogs instead.
    Array[File] chunkReports = if (run_without_splitting) then select_all([LRAA_direct.LRAA_chunk_report]) else select_all(select_first([LRAA_scatter.LRAA_chunk_report, []]))
    # One per contig shard, when build_sc_sparse_shards is set or single_cell builds
    # its matrices from shards (built after the mismapping filter when it runs). Empty
    # in every other mode.
    Array[File] scShardSparse = final_sc_shard_sparse

    # by_chunk only, empty otherwise.
    File? chunkPlan = chunk_scatter.chunkPlan
    Array[File] chunkLogs = select_first([chunk_scatter.chunkLogs, []])
    File? mergedTpmAudit = chunk_scatter.mergedTpmAudit
    File? mergeResult = chunk_scatter.mergeResult
    # The cut geometry this run CHOSE, in the format --chunk_plan /
    # internal_chunk_plan consumes: hand it to a second run to force it onto
    # identical chunk bounds. Geometry only -- no denominator, no chunk
    # directories. Null when the run chose none: internal_chunk_plan was supplied,
    # so the caller already holds the geometry, or no_chunk=true, so no cut was
    # placed. See the gather above.
    File? gatheredChunkPlan = gather_shard_cut_plans.gatheredChunkPlan

    # All optional because the collapse call is conditional: quant-only has no gtf to
    # collapse. Within a discovery run the two beds are always produced, while the
    # collapsed gtf and its merge report are absent if the input carried a splice
    # pattern under two gene_ids -- that case reports itself in geneConflicts rather
    # than failing the task, which would publish nothing at all.
    File? splicePatternCollapsedGTF = splice_pattern_collapse.collapsedGtf
    File? splicePatternCollapsedMergeReport = splice_pattern_collapse.mergeReport
    File? splicePatternCollapsedGeneConflicts = splice_pattern_collapse.geneConflictsReport
    File? tssBed = splice_pattern_collapse.tssBed
    File? polyaBed = splice_pattern_collapse.polyaBed

    # ===== Single-cell mode (single_cell = true); all null otherwise =====
    # The run's read-assignment accounting as a readable table.
    File? sc_read_assignment_summary = sc_collate_read_assignment_summary.collatedSummary
    # Cell x feature sparse matrices (all barcodes), and the gene / transcript /
    # splice-hash id mapping.
    File? sc_gene_sparse_tar_gz = sc_gene_tgz
    File? sc_isoform_sparse_tar_gz = sc_isoform_tgz
    File? sc_splice_pattern_sparse_tar_gz = sc_splice_tgz
    File? sc_gene_transcript_splicehash_mapping = sc_mapping
    # sc_nucseq only: gene_full (spliced + unspliced + ambiguous) and its three parts,
    # the per-barcode table of their totals and spliced / unspliced fractions, and the
    # strandedness check over the spliced reads.
    File? sc_gene_full_sparse_tar_gz = sc_build_gene_body.gene_full_sparse_dir_tgz
    File? sc_gene_spliced_sparse_tar_gz = sc_build_gene_body.gene_spliced_sparse_dir_tgz
    File? sc_gene_unspliced_sparse_tar_gz = sc_build_gene_body.gene_unspliced_sparse_dir_tgz
    File? sc_gene_ambiguous_sparse_tar_gz = sc_build_gene_body.gene_ambiguous_sparse_dir_tgz
    File? sc_gene_body_cell_stats = sc_build_gene_body.cell_stats_tsv
    File? sc_gene_body_strand_check = sc_build_gene_body.strand_check_tsv
    # Empty-droplet filter
    File? sc_filtered_gene_sparse_tar_gz = sc_filter_good_cells.filtered_gene_sparse_tar_gz
    File? sc_filtered_isoform_sparse_tar_gz = sc_filter_good_cells.filtered_isoform_sparse_tar_gz
    File? sc_filtered_splice_pattern_sparse_tar_gz = sc_filter_good_cells.filtered_splice_pattern_sparse_tar_gz
    File? sc_filtered_gene_full_sparse_tar_gz = sc_filter_good_cells.filtered_gene_full_sparse_tar_gz
    File? sc_good_cell_barcodes = sc_filter_good_cells.good_cell_barcodes
    File? sc_filtering_summary = sc_filter_good_cells.filtering_summary
    # Seurat clustering and UMAP
    File? seurat_umap_pdf = sc_seurat.umap_pdf
    File? seurat_umap_with_clusters_tsv = sc_seurat.umap_with_clusters_tsv
    File? seurat_rds_initial = sc_seurat.seurat_rds_initial
    File? seurat_rds = sc_seurat.seurat_rds
    File? seurat_cluster_assignments = sc_seurat.cluster_assignments_tsv
    File? seurat_gene_spans_tsv = sc_seurat.gene_spans_tsv
    File? seurat_variable_features_tsv = sc_seurat.variable_features_tsv
    File? seurat_min_features = sc_seurat.min_features_tsv
    # Per-cluster pseudobulk (when there are clusters): one quant.expr per cluster (the
    # run's quant summed over the cluster's cells), the assigned reads per cluster and
    # of barcodes in no cluster, and cluster x feature matrices.
    File? sc_cluster_exprs_tar = sc_tar_cluster_exprs.tar_gz
    File? sc_cluster_read_partition = sc_split_quant_by_cluster.read_partition_summary
    File? cluster_gene_counts_matrix = sc_cluster_pseudobulk.cluster_gene_counts_matrix
    File? cluster_gene_TPM_matrix = sc_cluster_pseudobulk.cluster_gene_TPM_matrix
    File? cluster_isoform_counts_matrix = sc_cluster_pseudobulk.cluster_isoform_counts_matrix
    File? cluster_isoform_TPM_matrix = sc_cluster_pseudobulk.cluster_isoform_TPM_matrix
    File? cluster_isoform_counts_forDiffIsoUsage = sc_cluster_pseudobulk.cluster_isoform_counts_forDiffIsoUsage
    # Gene symbols (ref_annot_gtf_source_gene_symbols): gffcompare against the reference,
    # and the matrices (filtered when the filter ran) with symbol-prefixed features.
    File? incl_gene_symbols_gffcompare_tracking = sc_gffcompare.tracking
    File? incl_gene_symbols_gffcompare_stats = sc_gffcompare.stats
    File? incl_gene_symbols_updated_gtf = sc_gene_symbols.updated_gtf
    File? incl_gene_symbols_updated_id_mappings = sc_gene_symbols.annotated_id_mappings
    File? incl_gene_symbols_gene_sparse_tar_gz = sc_gene_symbols.annotated_gene_sparse_tar_gz
    File? incl_gene_symbols_isoform_sparse_tar_gz = sc_gene_symbols.annotated_isoform_sparse_tar_gz
    File? incl_gene_symbols_splice_pattern_sparse_tar_gz = sc_gene_symbols.annotated_splice_pattern_sparse_tar_gz
    File? incl_gene_symbols_gene_full_sparse_tar_gz = sc_gene_symbols.annotated_gene_full_sparse_tar_gz
    File? incl_gene_symbols_gene_spliced_sparse_tar_gz = sc_gene_symbols.annotated_gene_spliced_sparse_tar_gz
    File? incl_gene_symbols_gene_unspliced_sparse_tar_gz = sc_gene_symbols.annotated_gene_unspliced_sparse_tar_gz
    File? incl_gene_symbols_gene_ambiguous_sparse_tar_gz = sc_gene_symbols.annotated_gene_ambiguous_sparse_tar_gz
    # The rDNA mask LRAA uses for referenceGenome (emit_rdna_mask_bed)
    File? rdna_mask_bed = sc_rdna_mask_bed.rdna_mask_bed
    }
}



 

task merge_GTFs {
    input {
        Int preemptible_tries = 3
        Array[File] gtfFiles
        String outputFilePrefix
        String docker
    }
    # Machine shape (v0.47.1, generated text, identical in every N2D task). cpu: and memory:
    # stay as they are, so miniwdl's reservations do not change; this only names the Terra VM
    # (miniwdl ignores predefinedMachineType). N2D rather than C3D because the task uses at most
    # 2 cores, and C3D has no 2-core shape, or stays on an HDD disk, and Compute Engine docs
    # appear not to offer pd-standard on C3D (unprobed).
    Int shape_cpu = 1
    Int shape_memGB = 16
    Int shape_cpu_tier = if shape_cpu <= 2 then 2
        else if shape_cpu <= 4 then 4
        else if shape_cpu <= 8 then 8
        else if shape_cpu <= 16 then 16
        else if shape_cpu <= 32 then 32
        else if shape_cpu <= 48 then 48
        else if shape_cpu <= 64 then 64
        else if shape_cpu <= 80 then 80
        else 96
    Int shape_mem_tier = if shape_memGB <= 16 then 2
        else if shape_memGB <= 32 then 4
        else if shape_memGB <= 64 then 8
        else if shape_memGB <= 128 then 16
        else if shape_memGB <= 256 then 32
        else if shape_memGB <= 384 then 48
        else if shape_memGB <= 512 then 64
        else if shape_memGB <= 640 then 80
        else 96
    Int shape_cores = if shape_cpu_tier >= shape_mem_tier then shape_cpu_tier else shape_mem_tier
    String machine_type = if shape_memGB <= shape_cores then "n2d-highcpu-~{shape_cores}"
        else if shape_memGB <= shape_cores * 4 then "n2d-standard-~{shape_cores}"
        else "n2d-highmem-~{shape_cores}"


    command <<<
        set -eo pipefail

        lraa_version="$(LRAA --version | awk '{print $NF}')"
        version_comment="# LRAA version ${lraa_version}"

        gtf_output="~{outputFilePrefix}.gtf"
        gtf_files_str="~{sep=' ' gtfFiles}"

        lraa_merge_header.py \
            --version_comment "$version_comment" \
            --inputs $gtf_files_str \
            --output "$gtf_output"

        # the merged header above stands in for the shard headers, so drop each
        # shard's whole leading comment block, not just its version line
        awk 'FNR == 1 { in_header = 1 } in_header && /^#/ { next } { in_header = 0; print }' \
            $gtf_files_str >> "$gtf_output"
    >>>

    output {
        File mergedGtfFile = "~{outputFilePrefix}.gtf"
    }
    
    runtime {
    
        predefinedMachineType: machine_type
    
        preemptible: preemptible_tries
        docker: docker
        cpu: 1
        # Fixed reservation, not scaled off inputs. A per-cluster shard was measured at
        # 1.55 GiB peak against the former 2 GiB (77%) in a v0.34.0 PBMC cluster-guided
        # run -- the only task in that run to approach its ceiling, and the reservation
        # does not grow with GTF size. Sized to 16 GiB so larger clusters cannot OOM this
        # (a hard, unrecoverable crash on Terra); the task is a single awk/header merge,
        # so the headroom costs one cheap VM.
        memory: "16 GiB"
        disks: "local-disk " + ceil(size(gtfFiles, "GB") * 2.0 + 5) + " SSD"
    }
}

task splice_pattern_collapse {
    # Isoforms sharing a gene_id and an intron chain become one model, and the distinct
    # TSS/PolyA sites of the INPUT models are reported with their support. The beds read
    # the uncollapsed gtf on purpose: a collapsed model spans several terminal variants,
    # so no single boundary count describes it.
    input {
        Int preemptible_tries = 3
        File lraaGtf
        String outputFilePrefix
        String docker
    }
    # Machine shape (v0.47.1, generated text, identical in every N2D task). cpu: and memory:
    # stay as they are, so miniwdl's reservations do not change; this only names the Terra VM
    # (miniwdl ignores predefinedMachineType). N2D rather than C3D because the task uses at most
    # 2 cores, and C3D has no 2-core shape, or stays on an HDD disk, and Compute Engine docs
    # appear not to offer pd-standard on C3D (unprobed).
    Int shape_cpu = 1
    Int shape_memGB = 16
    Int shape_cpu_tier = if shape_cpu <= 2 then 2
        else if shape_cpu <= 4 then 4
        else if shape_cpu <= 8 then 8
        else if shape_cpu <= 16 then 16
        else if shape_cpu <= 32 then 32
        else if shape_cpu <= 48 then 48
        else if shape_cpu <= 64 then 64
        else if shape_cpu <= 80 then 80
        else 96
    Int shape_mem_tier = if shape_memGB <= 16 then 2
        else if shape_memGB <= 32 then 4
        else if shape_memGB <= 64 then 8
        else if shape_memGB <= 128 then 16
        else if shape_memGB <= 256 then 32
        else if shape_memGB <= 384 then 48
        else if shape_memGB <= 512 then 64
        else if shape_memGB <= 640 then 80
        else 96
    Int shape_cores = if shape_cpu_tier >= shape_mem_tier then shape_cpu_tier else shape_mem_tier
    String machine_type = if shape_memGB <= shape_cores then "n2d-highcpu-~{shape_cores}"
        else if shape_memGB <= shape_cores * 4 then "n2d-standard-~{shape_cores}"
        else "n2d-highmem-~{shape_cores}"


    command <<<
        set -eo pipefail

        # --nonfatal_gene_conflicts, unlike the standalone default. A cross-gene splice
        # pattern means an upstream clustering invariant broke, not that this run's
        # models are unusable; failing here would delocalize nothing, discarding both
        # the completed run's artifacts and the report that names the conflict.
        collapse_LRAA_GTF_by_splice_pattern.py \
            --gtf ~{lraaGtf} \
            --output_gtf ~{outputFilePrefix}.splice_pattern_collapsed.gtf \
            --TSS_bed ~{outputFilePrefix}.TSS.bed \
            --PolyA_bed ~{outputFilePrefix}.PolyA.bed \
            --nonfatal_gene_conflicts
    >>>

    output {
        # Optional: absent exactly when the conflicts report below is non-empty.
        File? collapsedGtf = "~{outputFilePrefix}.splice_pattern_collapsed.gtf"
        File? mergeReport = "~{outputFilePrefix}.splice_pattern_collapsed.gtf.isoform_merge_report.tsv"
        # Required: written on every run, conflicts or not, so a missing file is never
        # confused with a run that did not check.
        File geneConflictsReport = "~{outputFilePrefix}.splice_pattern_collapsed.gtf.gene_conflicts.tsv"
        # Required: derived from the input gtf, so they do not depend on the collapse
        # succeeding. A run with no boundary calls still writes both, header only.
        File tssBed = "~{outputFilePrefix}.TSS.bed"
        File polyaBed = "~{outputFilePrefix}.PolyA.bed"
    }

    runtime {

        predefinedMachineType: machine_type

        preemptible: preemptible_tries
        docker: docker
        cpu: 1
        # Whole-gtf in memory, like merge_GTFs above, and sized to match it: the parse
        # materializes every transcript and its exon list at once.
        memory: "16 GiB"
        disks: "local-disk " + ceil(size(lraaGtf, "GB") * 3.0 + 5) + " SSD"
    }
}

task alignment_mismapping_filter {
    # Whole-genome alignment-mismapping filter (v0.40.0). Removes isoforms that are
    # alignment/strand-mismapping artifacts of a much-higher-expressed transcript
    # (wrong-strand near-mirrors, and cDNAs near-identical over most of their length
    # to a different-gene higher-expressed model, in either case carrying < 1% of
    # that model's expression). Outputs the filtered gtf and a filtered +
    # TPM-renormalized quant.expr (rows dropped, no requant needed), plus a log
    # naming every removed model. Whole-genome scale: it consumes the MERGED
    # genome-wide gtf + quant, never a per-shard slice.
    #
    # Given the merged read tracking (and the gene-body sidecar), it also writes them
    # corrected: rows of removed isoforms dropped, reads they shared re-split over the
    # read's surviving isoforms, reads with only removed isoforms unassigned, and the
    # quant.expr rows of the affected genes recomputed from the corrected tracking.
    # Off with config mismap_resplit_tracking = false in config_update_json; the
    # tracking outputs are then absent and callers fall back to the uncorrected file.
    input {
        Int preemptible_tries = 1
        File lraaGtf
        File lraaQuantExpr
        File? lraaQuantTracking
        File? lraaGeneBodyTracking
        # Only its mismap_* keys are used.
        String? config_update_json
        File referenceGenome
        String outputFilePrefix
        String docker
        String? oversimplify
        Int cpu = 4
        Int memoryGB = 32
    }
    # Machine shape (v0.47.1, generated text, identical in every C3D task). cpu: and memory:
    # stay as they are, so miniwdl's reservations do not change; this only names the Terra VM
    # (miniwdl ignores predefinedMachineType). The command's thread count stays on the
    # requested cpu even when the shape has more cores. Batch rejects 8 GiB on c3d-highcpu-4
    # (7.5 GiB passes), hence 7 for that tier: such a request steps up to c3d-standard-4.
    Int shape_cpu = cpu
    Int shape_memGB = memoryGB
    Int shape_cpu_tier = if shape_cpu <= 4 then 4
        else if shape_cpu <= 8 then 8
        else if shape_cpu <= 16 then 16
        else if shape_cpu <= 30 then 30
        else if shape_cpu <= 60 then 60
        else if shape_cpu <= 90 then 90
        else 180
    Int shape_mem_tier = if shape_memGB <= 32 then 4
        else if shape_memGB <= 64 then 8
        else if shape_memGB <= 128 then 16
        else if shape_memGB <= 240 then 30
        else if shape_memGB <= 480 then 60
        else if shape_memGB <= 720 then 90
        else 180
    Int shape_cores = if shape_cpu_tier >= shape_mem_tier then shape_cpu_tier else shape_mem_tier
    Int shape_highcpu_memGB = if shape_cores == 4 then 7
        else if shape_cores == 30 then 59
        else if shape_cores == 60 then 118
        else if shape_cores == 90 then 177
        else if shape_cores == 180 then 354
        else shape_cores * 2
    String machine_type = if shape_memGB <= shape_highcpu_memGB then "c3d-highcpu-~{shape_cores}"
        else if shape_memGB <= shape_cores * 4 then "c3d-standard-~{shape_cores}"
        else "c3d-highmem-~{shape_cores}"


    command <<<
        set -eo pipefail

        # pysam.FastaFile needs a .fai beside the fasta; the localized input dir may
        # be read-only, so index a local symlink.
        ln -s ~{referenceGenome} genome.fa
        samtools faidx genome.fa

        # Oversimplify contigs (e.g. chrM) are reference models carried forward whatever
        # the reads did; a coverage-driven filter must leave them untouched, or a
        # sparsely covered cluster-guided input loses different models than a dense one
        # and merge_LRAA_GTFs refuses the disagreeing per-input record sets.
        cat > lraa_config_update.json <<'LRAA_CONFIG_UPDATE_EOF'
~{default="" config_update_json}
LRAA_CONFIG_UPDATE_EOF

        # The corrected tracking keeps its input's compression; LRAA always writes
        # it gzipped, and the outputs are named so.
        filter_LRAA_isoforms_by_mismapping.py \
            --gtf ~{lraaGtf} \
            --quant_expr ~{lraaQuantExpr} \
            --config_update lraa_config_update.json \
            ~{if defined(lraaQuantTracking) then "--quant_tracking '" + lraaQuantTracking + "' --output_quant_tracking '" + outputFilePrefix + ".quant.tracking.gz'" else ""} \
            ~{if defined(lraaGeneBodyTracking) then "--gene_body_tracking '" + lraaGeneBodyTracking + "' --output_gene_body_tracking '" + outputFilePrefix + ".quant.gene_body.tracking.gz'" else ""} \
            --genome genome.fa \
            --output_gtf ~{outputFilePrefix}.gtf \
            --output_quant_expr ~{outputFilePrefix}.quant.expr \
            --output_log ~{outputFilePrefix}.mismapping_filter.log \
            ~{if defined(oversimplify) then "--oversimplify '" + oversimplify + "'" else ""} \
            --threads ~{cpu}
    >>>

    output {
        File filteredGtf = "~{outputFilePrefix}.gtf"
        File filteredQuantExpr = "~{outputFilePrefix}.quant.expr"
        File filterLog = "~{outputFilePrefix}.mismapping_filter.log"
        File? filteredQuantTracking = "~{outputFilePrefix}.quant.tracking.gz"
        File? filteredGeneBodyTracking = "~{outputFilePrefix}.quant.gene_body.tracking.gz"
    }

    runtime {

        predefinedMachineType: machine_type

        preemptible: preemptible_tries
        docker: docker
        cpu: cpu
        # Whole-gtf + all cDNA sequences in memory alongside a minimap2 all-vs-all,
        # sized to the whole-genome (direct) memory profile.
        memory: "~{memoryGB} GiB"
        # The tracking and gene-body sidecar are read in and written out once each.
        disks: "local-disk " + ceil(size(lraaGtf, "GB") * 3.0 + size(referenceGenome, "GB") * 2.0 + size(lraaQuantTracking, "GB") * 2.2 + size(lraaGeneBodyTracking, "GB") * 2.2 + 10) + " SSD"
    }
}

task gather_shard_cut_plans {
    # One shared chunk plan out of the cut geometry the shards of THIS run already
    # chose. Not a second cut selection: each shard's make-chunks phase wrote its
    # own contigs' geometry beside the .cuts.json records that produced it, and this
    # merges those under a single strandless source. See
    # util/misc/gather_shard_cut_plans.py for what it refuses and why the envelope
    # cannot be a concatenation of the shards' own sources.
    #
    # Tiny by construction -- one JSON object per contig, no reads -- so this is
    # sized at the floor rather than off its inputs.
    input {
        Int preemptible_tries = 3
        Array[File] shardCutPlans
        String outputFilePrefix
        String docker
    }
    # Machine shape (v0.47.1, generated text, identical in every N2D task). cpu: and memory:
    # stay as they are, so miniwdl's reservations do not change; this only names the Terra VM
    # (miniwdl ignores predefinedMachineType). N2D rather than C3D because the task uses at most
    # 2 cores, and C3D has no 2-core shape, or stays on an HDD disk, and Compute Engine docs
    # appear not to offer pd-standard on C3D (unprobed).
    Int shape_cpu = 1
    Int shape_memGB = 2
    Int shape_cpu_tier = if shape_cpu <= 2 then 2
        else if shape_cpu <= 4 then 4
        else if shape_cpu <= 8 then 8
        else if shape_cpu <= 16 then 16
        else if shape_cpu <= 32 then 32
        else if shape_cpu <= 48 then 48
        else if shape_cpu <= 64 then 64
        else if shape_cpu <= 80 then 80
        else 96
    Int shape_mem_tier = if shape_memGB <= 16 then 2
        else if shape_memGB <= 32 then 4
        else if shape_memGB <= 64 then 8
        else if shape_memGB <= 128 then 16
        else if shape_memGB <= 256 then 32
        else if shape_memGB <= 384 then 48
        else if shape_memGB <= 512 then 64
        else if shape_memGB <= 640 then 80
        else 96
    Int shape_cores = if shape_cpu_tier >= shape_mem_tier then shape_cpu_tier else shape_mem_tier
    String machine_type = if shape_memGB <= shape_cores then "n2d-highcpu-~{shape_cores}"
        else if shape_memGB <= shape_cores * 4 then "n2d-standard-~{shape_cores}"
        else "n2d-highmem-~{shape_cores}"


    command <<<
    set -eo pipefail

    gather_shard_cut_plans.py \
        --shard_plans ~{sep=' ' shardCutPlans} \
        --output "~{outputFilePrefix}.shared_chunk_plan.json"
    >>>

    output {
        File gatheredChunkPlan = "~{outputFilePrefix}.shared_chunk_plan.json"
    }

    runtime {

        predefinedMachineType: machine_type

        preemptible: preemptible_tries
        docker: docker
        cpu: 1
        memory: "2 GiB"
        disks: "local-disk " + ceil(size(shardCutPlans, "GB") * 2.0 + 5) + " SSD"
    }
}


task mergeQuantResults {
    input {
        Int preemptible_tries = 3
        Array[File] quantExprFiles
        Array[File] quantTrackingFiles
        String outputFilePrefix
        String docker
    }

    # Cores for the per-shard tracking merge below.
    Int merge_cpu = 4

    Float quantExprGB = size(quantExprFiles, "GB")
    Float quantTrackingGB = size(quantTrackingFiles, "GB")
    # The merge concatenates the shard expr files and streams the shard trackings into one
    # gzip, so disk needs the localized inputs plus a copy of them: 2.2x total input.
    Float mergeDiskRawGB = (quantExprGB + quantTrackingGB) * 2.2 + 5.0
    # Machine shape (v0.47.1, generated text, identical in every C3D task). cpu: and memory:
    # stay as they are, so miniwdl's reservations do not change; this only names the Terra VM
    # (miniwdl ignores predefinedMachineType). The command's thread count stays on the
    # requested cpu even when the shape has more cores. Batch rejects 8 GiB on c3d-highcpu-4
    # (7.5 GiB passes), hence 7 for that tier: such a request steps up to c3d-standard-4.
    Int shape_cpu = merge_cpu
    Int shape_memGB = 4
    Int shape_cpu_tier = if shape_cpu <= 4 then 4
        else if shape_cpu <= 8 then 8
        else if shape_cpu <= 16 then 16
        else if shape_cpu <= 30 then 30
        else if shape_cpu <= 60 then 60
        else if shape_cpu <= 90 then 90
        else 180
    Int shape_mem_tier = if shape_memGB <= 32 then 4
        else if shape_memGB <= 64 then 8
        else if shape_memGB <= 128 then 16
        else if shape_memGB <= 240 then 30
        else if shape_memGB <= 480 then 60
        else if shape_memGB <= 720 then 90
        else 180
    Int shape_cores = if shape_cpu_tier >= shape_mem_tier then shape_cpu_tier else shape_mem_tier
    Int shape_highcpu_memGB = if shape_cores == 4 then 7
        else if shape_cores == 30 then 59
        else if shape_cores == 60 then 118
        else if shape_cores == 90 then 177
        else if shape_cores == 180 then 354
        else shape_cores * 2
    String machine_type = if shape_memGB <= shape_highcpu_memGB then "c3d-highcpu-~{shape_cores}"
        else if shape_memGB <= shape_cores * 4 then "c3d-standard-~{shape_cores}"
        else "c3d-highmem-~{shape_cores}"


    command <<<
    set -eo pipefail

    lraa_version="$(LRAA --version | awk '{print $NF}')"
    export LRAA_VERSION_COMMENT="# LRAA version ${lraa_version}"

    lraa_merge_header.py \
        --version_comment "$LRAA_VERSION_COMMENT" \
        --inputs ~{sep=' ' quantExprFiles} \
        --output merge_header.txt

    prepend_lraa_merge_header() {
        local path="$1"
        local tmp="${path}.with_lraa_header"
        if [[ -s "$path" ]] && head -n 1 "$path" | grep -qxF "$LRAA_VERSION_COMMENT"; then
            return
        fi
        cat merge_header.txt "$path" > "$tmp"
        mv "$tmp" "$path"
    }

    merge_LRAA_quant_expr.py \
        --output "~{outputFilePrefix}.quant.expr" \
        --quant_files ~{sep=' ' quantExprFiles}

    prepend_lraa_merge_header "~{outputFilePrefix}.quant.expr"

    # Same result as the former single-stream python gzip loop (the merge header once, then
    # every shard's rows with '#' lines and repeated column headers dropped), but each shard
    # is processed by its own job and the parts are concatenated in input order. The output
    # is a multi-member gzip: its decompressed bytes are what is unchanged, not the .gz bytes.
    set -o pipefail
    mkdir parts
    mapfile -t inputs < ~{write_lines(quantTrackingFiles)}
    n=${#inputs[@]}

    # Schema check: each shard's column header (first non-'#' line) must match the first
    # shard that has one. A shard with no such line contributes nothing.
    first=-1
    for i in "${!inputs[@]}"; do
        { gzip -dcf "${inputs[$i]}" | grep -a -m1 -v '^#' > parts/hdr.$i || true; }
        if [ -s parts/hdr.$i ]; then
            if [ $first -lt 0 ]; then
                first=$i
            elif ! cmp -s parts/hdr.$first parts/hdr.$i; then
                echo "Cannot merge tracking files with different schemas: ${inputs[$i]} differs from the first input" >&2
                exit 1
            fi
        fi
    done

    # merge_cpu jobs at a time; spare cores go to the compressors when shards are few.
    threads_per_job=$(( ~{merge_cpu} / n ))
    if [ $threads_per_job -lt 1 ]; then threads_per_job=1; fi
    for i in "${!inputs[@]}"; do
        while [ "$(jobs -rp | wc -l)" -ge ~{merge_cpu} ]; do wait -n; done
        (
            set -o pipefail
            gzip -dcf "${inputs[$i]}" | { grep -a -v '^#' || [ $? -eq 1 ]; } \
                | { if [ $i -eq $first ]; then cat; else tail -n +2; fi; } \
                | pigz -n -p $threads_per_job > parts/part.$i.gz
            touch parts/ok.$i
        ) &
    done
    wait
    # A failed background job does not fail a bare 'wait', so check that each one finished.
    for i in "${!inputs[@]}"; do
        if [ ! -e parts/ok.$i ]; then echo "Failed to process ${inputs[$i]}" >&2; exit 1; fi
    done

    pigz -n -c merge_header.txt > "~{outputFilePrefix}.quant.tracking.gz"
    for i in "${!inputs[@]}"; do
        cat parts/part.$i.gz >> "~{outputFilePrefix}.quant.tracking.gz"
        rm parts/part.$i.gz
    done

    >>>

    output {
        File mergedQuantExprFile = "~{outputFilePrefix}.quant.expr"
        File mergedQuantTrackingFile = "~{outputFilePrefix}.quant.tracking.gz"
    }
    
    runtime {
    
        predefinedMachineType: machine_type
    
        preemptible: preemptible_tries
        docker: docker
        cpu: merge_cpu
        memory: "4 GiB"
        disks: "local-disk " + ceil(mergeDiskRawGB) + " SSD"
    }
}

task mergeGeneBodyTracking {
    input {
        Int preemptible_tries = 3
        Array[File] geneBodyTrackingFiles
        Int numShards
        String outputFilePrefix
        String docker
    }

    Int disksize = 20 + ceil(2.2 * size(geneBodyTrackingFiles, "GB"))
    # Machine shape (v0.47.1, generated text, identical in every N2D task). cpu: and memory:
    # stay as they are, so miniwdl's reservations do not change; this only names the Terra VM
    # (miniwdl ignores predefinedMachineType). N2D rather than C3D because the task uses at most
    # 2 cores, and C3D has no 2-core shape, or stays on an HDD disk, and Compute Engine docs
    # appear not to offer pd-standard on C3D (unprobed).
    Int shape_cpu = 1
    Int shape_memGB = 2
    Int shape_cpu_tier = if shape_cpu <= 2 then 2
        else if shape_cpu <= 4 then 4
        else if shape_cpu <= 8 then 8
        else if shape_cpu <= 16 then 16
        else if shape_cpu <= 32 then 32
        else if shape_cpu <= 48 then 48
        else if shape_cpu <= 64 then 64
        else if shape_cpu <= 80 then 80
        else 96
    Int shape_mem_tier = if shape_memGB <= 16 then 2
        else if shape_memGB <= 32 then 4
        else if shape_memGB <= 64 then 8
        else if shape_memGB <= 128 then 16
        else if shape_memGB <= 256 then 32
        else if shape_memGB <= 384 then 48
        else if shape_memGB <= 512 then 64
        else if shape_memGB <= 640 then 80
        else 96
    Int shape_cores = if shape_cpu_tier >= shape_mem_tier then shape_cpu_tier else shape_mem_tier
    String machine_type = if shape_memGB <= shape_cores then "n2d-highcpu-~{shape_cores}"
        else if shape_memGB <= shape_cores * 4 then "n2d-standard-~{shape_cores}"
        else "n2d-highmem-~{shape_cores}"


    command <<<
        set -euo pipefail

        # Every shard writes one when the key is on, header-only if it saw no reads, so
        # a short list is a shard that lost its sidecar, not one with nothing to say.
        if [[ ~{length(geneBodyTrackingFiles)} -ne ~{numShards} ]]; then
            echo "gene-body sidecars from ~{length(geneBodyTrackingFiles)} of ~{numShards} shards" >&2
            exit 1
        fi

        concat_gene_body_tracking.py \
            --inputs ~{sep=' ' geneBodyTrackingFiles} \
            --output "~{outputFilePrefix}.quant.gene_body.tracking.gz"
    >>>

    output {
        File mergedGeneBodyTrackingFile = "~{outputFilePrefix}.quant.gene_body.tracking.gz"
    }

    runtime {

        predefinedMachineType: machine_type

        preemptible: preemptible_tries
        docker: docker
        cpu: 1
        memory: "2 GiB"
        disks: "local-disk ~{disksize} SSD"
    }
}


task mergeReadAssignmentSummaries {
    input {
        Int preemptible_tries = 3
        Array[File] summaryFiles
        String outputFilePrefix
        String docker
    }
    # Machine shape (v0.47.1, generated text, identical in every N2D task). cpu: and memory:
    # stay as they are, so miniwdl's reservations do not change; this only names the Terra VM
    # (miniwdl ignores predefinedMachineType). N2D rather than C3D because the task uses at most
    # 2 cores, and C3D has no 2-core shape, or stays on an HDD disk, and Compute Engine docs
    # appear not to offer pd-standard on C3D (unprobed).
    Int shape_cpu = 1
    Int shape_memGB = 2
    Int shape_cpu_tier = if shape_cpu <= 2 then 2
        else if shape_cpu <= 4 then 4
        else if shape_cpu <= 8 then 8
        else if shape_cpu <= 16 then 16
        else if shape_cpu <= 32 then 32
        else if shape_cpu <= 48 then 48
        else if shape_cpu <= 64 then 64
        else if shape_cpu <= 80 then 80
        else 96
    Int shape_mem_tier = if shape_memGB <= 16 then 2
        else if shape_memGB <= 32 then 4
        else if shape_memGB <= 64 then 8
        else if shape_memGB <= 128 then 16
        else if shape_memGB <= 256 then 32
        else if shape_memGB <= 384 then 48
        else if shape_memGB <= 512 then 64
        else if shape_memGB <= 640 then 80
        else 96
    Int shape_cores = if shape_cpu_tier >= shape_mem_tier then shape_cpu_tier else shape_mem_tier
    String machine_type = if shape_memGB <= shape_cores then "n2d-highcpu-~{shape_cores}"
        else if shape_memGB <= shape_cores * 4 then "n2d-standard-~{shape_cores}"
        else "n2d-highmem-~{shape_cores}"


    command <<<
    set -eo pipefail

    python -c '
import csv
from pathlib import Path

summary_files = [Path(p) for p in """~{sep="\n" summaryFiles}""".splitlines() if p.strip()]
out_path = Path("~{outputFilePrefix}.read_assignment.summary.tsv")

fieldnames = None
worker_rows = []
total_keys = [
    "reads_total",
    "reads_kept_genome",
    "reads_selected_tx_total",
    "reads_selected_tx_missing_genome",
    "reads_selected_tx_failed_genome",
    "reads_rescue_requested",
    "reads_rescue_rescued",
    "reads_rescue_unrescued",
    "reads_rescue_requested_failed_genome",
    "reads_rescue_requested_unassigned_quant",
    "reads_rescue_declined_locality",
    "reads_rescue_displaced_locality",
    "alignments_rescue_rejected_locality",
]
totals = {key: 0 for key in total_keys}

for summary_file in summary_files:
    with summary_file.open("rt", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if fieldnames is None:
            fieldnames = list(reader.fieldnames or [])
        for row in reader:
            if row.get("row_type") == "TOTAL":
                continue
            worker_rows.append(row)
            for key in total_keys:
                totals[key] += int(row.get(key, 0) or 0)

if fieldnames is None:
    fieldnames = [
        "row_type",
        "chunk_id",
        "contig_acc",
        "contig_strand",
        "reads_total",
        "reads_kept_genome",
        "frac_kept_genome",
        "reads_selected_tx_total",
        "frac_selected_tx_total",
        "reads_selected_tx_missing_genome",
        "frac_selected_tx_missing_genome",
        "reads_selected_tx_failed_genome",
        "frac_selected_tx_failed_genome",
        "reads_rescue_requested",
        "frac_rescue_requested",
        "reads_rescue_rescued",
        "frac_rescue_rescued",
        "frac_rescue_rescued_of_requested",
        "reads_rescue_unrescued",
        "frac_rescue_unrescued",
        "frac_rescue_unrescued_of_requested",
        "reads_rescue_requested_failed_genome",
        "frac_rescue_requested_failed_genome",
        "reads_rescue_requested_unassigned_quant",
        "frac_rescue_requested_unassigned_quant",
        "reads_rescue_declined_locality",
        "reads_rescue_displaced_locality",
        "alignments_rescue_rejected_locality",
        "rescue_alignment_rejections",
    ]

total_reads = totals["reads_total"]

def frac(key):
    if total_reads <= 0:
        return "0.000000"
    return f"{float(totals[key]) / float(total_reads):.6f}"

total_row = {field: "" for field in fieldnames}
total_row["row_type"] = "TOTAL"
total_row["contig_acc"] = "TOTAL"
total_row["contig_strand"] = "."
for key in total_keys:
    total_row[key] = str(totals[key])
total_row["frac_kept_genome"] = frac("reads_kept_genome")
total_row["frac_selected_tx_total"] = frac("reads_selected_tx_total")
total_row["frac_selected_tx_missing_genome"] = frac("reads_selected_tx_missing_genome")
total_row["frac_selected_tx_failed_genome"] = frac("reads_selected_tx_failed_genome")
total_row["frac_rescue_requested"] = frac("reads_rescue_requested")
total_row["frac_rescue_rescued"] = frac("reads_rescue_rescued")
total_row["frac_rescue_unrescued"] = frac("reads_rescue_unrescued")
requested = totals["reads_rescue_requested"]
rescued = totals["reads_rescue_rescued"]
unrescued = totals["reads_rescue_unrescued"]
if requested > 0:
    total_row["frac_rescue_rescued_of_requested"] = f"{float(rescued) / float(requested):.6f}"
    total_row["frac_rescue_unrescued_of_requested"] = f"{float(unrescued) / float(requested):.6f}"
else:
    total_row["frac_rescue_rescued_of_requested"] = "0.000000"
    total_row["frac_rescue_unrescued_of_requested"] = "0.000000"
total_row["frac_rescue_requested_failed_genome"] = frac("reads_rescue_requested_failed_genome")
total_row["frac_rescue_requested_unassigned_quant"] = frac("reads_rescue_requested_unassigned_quant")

with out_path.open("wt", newline="") as ofh:
    writer = csv.DictWriter(ofh, fieldnames=fieldnames, delimiter="\t")
    writer.writeheader()
    for row in worker_rows:
        writer.writerow(row)
    writer.writerow(total_row)
'
    >>>

    output {
        File mergedSummaryFile = "~{outputFilePrefix}.read_assignment.summary.tsv"
    }

    runtime {

        predefinedMachineType: machine_type

        preemptible: preemptible_tries
        docker: docker
        cpu: 1
        memory: "2 GiB"
        disks: "local-disk " + ceil(size(summaryFiles, "GB") * 2.0 + 5) + " SSD"
    }
}

task validate_scattering {
    # WDL 1.0 has neither an enum nor a fail(), so the refusals live in a task
    # whose command exits non-zero. One place, named values in the message, and it
    # runs before anything expensive.
    input {
        Int preemptible_tries = 3
        String scattering
        String main_chromosomes
        Boolean region_given
        Boolean chunk_plan_given
        Boolean no_chunk
        String docker
    }
    # Machine shape (v0.47.1, generated text, identical in every N2D task). cpu: and memory:
    # stay as they are, so miniwdl's reservations do not change; this only names the Terra VM
    # (miniwdl ignores predefinedMachineType). N2D rather than C3D because the task uses at most
    # 2 cores, and C3D has no 2-core shape, or stays on an HDD disk, and Compute Engine docs
    # appear not to offer pd-standard on C3D (unprobed).
    Int shape_cpu = 1
    Int shape_memGB = 1
    Int shape_cpu_tier = if shape_cpu <= 2 then 2
        else if shape_cpu <= 4 then 4
        else if shape_cpu <= 8 then 8
        else if shape_cpu <= 16 then 16
        else if shape_cpu <= 32 then 32
        else if shape_cpu <= 48 then 48
        else if shape_cpu <= 64 then 64
        else if shape_cpu <= 80 then 80
        else 96
    Int shape_mem_tier = if shape_memGB <= 16 then 2
        else if shape_memGB <= 32 then 4
        else if shape_memGB <= 64 then 8
        else if shape_memGB <= 128 then 16
        else if shape_memGB <= 256 then 32
        else if shape_memGB <= 384 then 48
        else if shape_memGB <= 512 then 64
        else if shape_memGB <= 640 then 80
        else 96
    Int shape_cores = if shape_cpu_tier >= shape_mem_tier then shape_cpu_tier else shape_mem_tier
    String machine_type = if shape_memGB <= shape_cores then "n2d-highcpu-~{shape_cores}"
        else if shape_memGB <= shape_cores * 4 then "n2d-standard-~{shape_cores}"
        else "n2d-highmem-~{shape_cores}"


    command <<<
    set -euo pipefail

    # by_chunk is deliberately NOT selectable, while everything that implements it
    # stays in place: the subworkflow, its call, and its inputs are untouched, so
    # re-enabling it is this case statement and nothing else. Rejected here rather
    # than removed so a workflow that still sets it fails immediately with a reason,
    # instead of silently running a different scattering than it asked for.
    case "~{scattering}" in
        off|by_chromosome) ;;
        by_chunk)
            echo "Error: scattering=by_chunk is not currently selectable; use by_chromosome or off" >&2
            exit 1
            ;;
        *)
            echo "Error: scattering must be off or by_chromosome; got '~{scattering}'" >&2
            exit 1
            ;;
    esac

    n=$(echo "~{main_chromosomes}" | wc -w)

    # region restricts to one interval, which only the unscattered path forwards
    # to LRAA. Scattering a partition across a region is two ways of saying the
    # same thing, and the combination would silently ignore one of them.
    if [[ "~{region_given}" == "true" && "~{scattering}" != "off" ]]; then
        echo "Error: region requires scattering=off; got scattering=~{scattering}" >&2
        exit 1
    fi

    # off runs ONE LRAA invocation, whose own restriction is a single --contig or
    # a --region. A list of contigs has no representation there, so it is refused
    # rather than partly honoured.
    if [[ "~{scattering}" == "off" && "${n}" -gt 1 ]]; then
        echo "Error: scattering=off accepts at most one contig in main_chromosomes, got ${n}: ~{main_chromosomes}" >&2
        exit 1
    fi

    # A chunk plan is geometry shared between SIBLING runs, and off has no siblings:
    # it is one whole-genome invocation, so there is nothing for its cut positions to
    # have to agree with. by_chunk and by_chromosome both consume it -- by_chromosome
    # because LRAA_runner passes --chunk unconditionally, so every chromosome shard
    # chunks internally and would otherwise choose its own cuts.
    #
    # Refused rather than dropped: a caller passing a plan is asserting that every
    # sibling run cuts at the SAME positions, and silently ignoring it would give each
    # run its own geometry again -- the defect the plan exists to remove, and invisible
    # in the outputs.
    if [[ "~{chunk_plan_given}" == "true" && "~{scattering}" == "off" ]]; then
        echo "Error: internal_chunk_plan requires scattering=by_chunk or by_chromosome; got scattering=off" >&2
        exit 1
    fi

    # no_chunk turns chunking OFF inside each LRAA invocation, which leaves
    # by_chunk with nothing to scatter over: that mode exists to fan out across cut
    # positions, and unchunked runs place none. Refused rather than resolved by
    # precedence, because either silent winner is wrong -- honouring by_chunk gives
    # a chunked run to a caller who asked for none, and honouring no_chunk gives one
    # whole-genome invocation to a caller who asked for a scatter.
    if [[ "~{no_chunk}" == "true" && "~{scattering}" == "by_chunk" ]]; then
        echo "Error: no_chunk cannot be combined with scattering=by_chunk; there are no chunks to scatter over" >&2
        exit 1
    fi

    # And a plan is cut geometry, which an unchunked run has no use for. The rule
    # above about by_chromosome consuming a plan holds only because --chunk was
    # unconditional; with no_chunk the shards do not chunk, so a supplied plan would
    # be silently unused -- the same invisible-drop this file refuses elsewhere.
    if [[ "~{no_chunk}" == "true" && "~{chunk_plan_given}" == "true" ]]; then
        echo "Error: internal_chunk_plan is cut geometry and no_chunk places no cuts; drop one" >&2
        exit 1
    fi

    echo "scattering=~{scattering} contigs=${n} region=~{region_given} chunk_plan=~{chunk_plan_given} no_chunk=~{no_chunk}"
    >>>

    output {
        String checked = read_string(stdout())
    }

    runtime {

        predefinedMachineType: machine_type

        preemptible: preemptible_tries
        docker: docker
        cpu: 1
        memory: "1 GiB"
        disks: "local-disk 10 HDD"
    }
}


task calibrate_TSS_cap_signature {
    # LRAA's library-level cap calibration (pylib/TSS_cap_calibration.py) on the whole
    # bam, or, given precomputed_calibration_json, just its merge. Outputs the caller's
    # config with the calibration merged in, the calibration keys alone, and the
    # report. Both carry TSS_cap_prepass false, so the runs they reach never calibrate
    # on their own subset of the reads (an undetermined library then falls back to
    # each graph build's own decision, as in LRAA itself).
    input {
        Int preemptible_tries = 3
        String sample_id
        File inputBAM
        File referenceGenome
        String? config_update_json
        String? precomputed_calibration_json
        String docker
        Int cpu = 8
        Int memoryGB = 16
    }

    Int disk_gb = ceil(size(inputBAM, "GB") * 1.2 + size(referenceGenome, "GB") * 2.0 + 20.0)
    # Machine shape (v0.47.1, generated text, identical in every C3D task). cpu: and memory:
    # stay as they are, so miniwdl's reservations do not change; this only names the Terra VM
    # (miniwdl ignores predefinedMachineType). The command's thread count stays on the
    # requested cpu even when the shape has more cores. Batch rejects 8 GiB on c3d-highcpu-4
    # (7.5 GiB passes), hence 7 for that tier: such a request steps up to c3d-standard-4.
    Int shape_cpu = cpu
    Int shape_memGB = memoryGB
    Int shape_cpu_tier = if shape_cpu <= 4 then 4
        else if shape_cpu <= 8 then 8
        else if shape_cpu <= 16 then 16
        else if shape_cpu <= 30 then 30
        else if shape_cpu <= 60 then 60
        else if shape_cpu <= 90 then 90
        else 180
    Int shape_mem_tier = if shape_memGB <= 32 then 4
        else if shape_memGB <= 64 then 8
        else if shape_memGB <= 128 then 16
        else if shape_memGB <= 240 then 30
        else if shape_memGB <= 480 then 60
        else if shape_memGB <= 720 then 90
        else 180
    Int shape_cores = if shape_cpu_tier >= shape_mem_tier then shape_cpu_tier else shape_mem_tier
    Int shape_highcpu_memGB = if shape_cores == 4 then 7
        else if shape_cores == 30 then 59
        else if shape_cores == 60 then 118
        else if shape_cores == 90 then 177
        else if shape_cores == 180 then 354
        else shape_cores * 2
    String machine_type = if shape_memGB <= shape_highcpu_memGB then "c3d-highcpu-~{shape_cores}"
        else if shape_memGB <= shape_cores * 4 then "c3d-standard-~{shape_cores}"
        else "c3d-highmem-~{shape_cores}"


    command <<<
        set -euo pipefail

        cat > user_config.json <<'LRAA_CONFIG_UPDATE_EOF'
~{default="" config_update_json}
LRAA_CONFIG_UPDATE_EOF
        cat > precomputed.json <<'LRAA_CAP_CALIBRATION_EOF'
~{default="" precomputed_calibration_json}
LRAA_CAP_CALIBRATION_EOF

        if [[ -n "$(tr -d '[:space:]' < precomputed.json)" ]]; then
            # merge only: a calibration made on the whole library elsewhere
            cp precomputed.json calibration.json
        else
            # the inputs may be mounted read-only: index local symlinks
            ln -s ~{inputBAM} reads.bam
            samtools index -@ ~{cpu} reads.bam
            ln -s ~{referenceGenome} genome.fa
            samtools faidx genome.fa
            cfg=()
            if [[ -n "$(tr -d '[:space:]' < user_config.json)" ]]; then
                cfg=(--config_update user_config.json)
            fi
            calibrate_TSS_cap_signature.py --bam reads.bam --genome genome.fa \
                --cpu ~{cpu} --output_prefix ~{sample_id} "${cfg[@]}"
            cp ~{sample_id}.TSS_cap_calibration.config.json calibration.json
        fi

        python3 - <<'MERGE_EOF'
import json
def load(path):
    txt = open(path).read().strip()
    return json.loads(txt) if txt else {}
merged = load("user_config.json")
cal = load("calibration.json")
cal["TSS_cap_prepass"] = False
merged.update(cal)
json.dump(cal, open("calibration.json", "w"), sort_keys=True)
json.dump(merged, open("merged_config.json", "w"), sort_keys=True)
MERGE_EOF
        cat merged_config.json
    >>>

    output {
        String merged_config_json = read_string("merged_config.json")
        String calibration_json = read_string("calibration.json")
        Array[File] report_files = glob("~{sample_id}.TSS_cap_calibration.*")
    }

    runtime {

        predefinedMachineType: machine_type

        preemptible: preemptible_tries
        docker: docker
        cpu: cpu
        memory: "~{memoryGB} GiB"
        disks: "local-disk " + disk_gb + " SSD"
    }
}


task count_bam {
  input {
    Int preemptible_tries = 3
    File bam
        # CORE BUDGET, not a thread count -- samtools_extra_threads below is derived
        # from it. Name kept for callers that already bind it.
        #
        # Was 16, which is a whole-swarm reservation on a 16-core single-worker
        # swarm: nothing else can be placed while it runs, and this task runs once
        # per per-cluster LRAA_wf -- 14 to 32 times in a single-cell run -- to do one
        # `samtools view -c`. See the derivation below for why 5 rather than 4.
        Int samtools_threads = 5
        String docker
  }

    # samtools' -@ is ADDITIONAL threads, so N there means N+1 running, and a
    # reservation equal to N under-declares by one. Spend the budget minus the main
    # thread, capped at 4 additional because `samtools view` stops scaling there.
    #
    # Measured, 1.30 GiB slice of a real library, best of two, cache warm, wall s:
    #   -@ 2 -> 3.81   -@ 3 -> 2.58   -@ 4 -> 1.97   -@ 5 -> 1.63   -@ 8 -> 1.67
    # Fraction of linear speedup per RESERVED core (N+1): 0.66 / 0.77 / 0.81 / 0.81
    # / 0.53. Budget 5 (-@ 4) is the knee; budget 4 would mean -@ 3, 31% slower.
    #
    # WDL 1.0 has no min() -- 1.1 builtin, rejected by both miniwdl and womtool --
    # hence the conditional.
    Int samtools_extra_threads = if samtools_threads - 1 < 4 then samtools_threads - 1 else 4

    Float bam_size_gb = size(bam, "GB")
    Float estimated_disk = ceil(bam_size_gb * 2.2 + 20.0)
    Float disk_gb = if estimated_disk > 150.0 then estimated_disk else 150.0
    Int disk_gb_int = ceil(disk_gb)
    # Machine shape (v0.47.1, generated text, identical in every C3D task). cpu: and memory:
    # stay as they are, so miniwdl's reservations do not change; this only names the Terra VM
    # (miniwdl ignores predefinedMachineType). The command's thread count stays on the
    # requested cpu even when the shape has more cores. Batch rejects 8 GiB on c3d-highcpu-4
    # (7.5 GiB passes), hence 7 for that tier: such a request steps up to c3d-standard-4.
    Int shape_cpu = samtools_threads
    Int shape_memGB = 8
    Int shape_cpu_tier = if shape_cpu <= 4 then 4
        else if shape_cpu <= 8 then 8
        else if shape_cpu <= 16 then 16
        else if shape_cpu <= 30 then 30
        else if shape_cpu <= 60 then 60
        else if shape_cpu <= 90 then 90
        else 180
    Int shape_mem_tier = if shape_memGB <= 32 then 4
        else if shape_memGB <= 64 then 8
        else if shape_memGB <= 128 then 16
        else if shape_memGB <= 240 then 30
        else if shape_memGB <= 480 then 60
        else if shape_memGB <= 720 then 90
        else 180
    Int shape_cores = if shape_cpu_tier >= shape_mem_tier then shape_cpu_tier else shape_mem_tier
    Int shape_highcpu_memGB = if shape_cores == 4 then 7
        else if shape_cores == 30 then 59
        else if shape_cores == 60 then 118
        else if shape_cores == 90 then 177
        else if shape_cores == 180 then 354
        else shape_cores * 2
    String machine_type = if shape_memGB <= shape_highcpu_memGB then "c3d-highcpu-~{shape_cores}"
        else if shape_memGB <= shape_cores * 4 then "c3d-standard-~{shape_cores}"
        else "c3d-highmem-~{shape_cores}"


  command <<<
    set -ex
        # -F 0x904 drops unmapped/secondary/supplementary so this matches
        # count_reads_from_bam() in the LRAA driver: one count per genome-mapped
        # read. Both paths must agree or TPM depends on which one ran.
        samtools view -@ ~{samtools_extra_threads} -c -F 0x904 ~{bam}

  >>>

  runtime {

      predefinedMachineType: machine_type

      preemptible: preemptible_tries
        docker: docker
        disks: "local-disk " + disk_gb_int + " SSD"
        cpu: samtools_threads
        memory: "8G"
  }
  output {
    Int count = read_int(stdout())
  }
}



task derive_contigs {
    # The contig list by_chromosome scatters over when the caller named none:
    # every reference the genome fasta and the bam header AGREE on, in fasta
    # order. Same rule ChunkedRun.enumerate_prep_contigs applies for chunking,
    # and for the same reason -- a reference absent from the bam header cannot
    # hold a record, so scattering a task for it produces an empty shard, while
    # a whole-genome fasta carries enough unplaced scaffolds to turn that into
    # hundreds of them.
    input {
        Int preemptible_tries = 3
        File referenceGenome
        File inputBAM
        String docker
    }
    # Machine shape (v0.47.1, generated text, identical in every N2D task). cpu: and memory:
    # stay as they are, so miniwdl's reservations do not change; this only names the Terra VM
    # (miniwdl ignores predefinedMachineType). N2D rather than C3D because the task uses at most
    # 2 cores, and C3D has no 2-core shape, or stays on an HDD disk, and Compute Engine docs
    # appear not to offer pd-standard on C3D (unprobed).
    Int shape_cpu = 1
    Int shape_memGB = 2
    Int shape_cpu_tier = if shape_cpu <= 2 then 2
        else if shape_cpu <= 4 then 4
        else if shape_cpu <= 8 then 8
        else if shape_cpu <= 16 then 16
        else if shape_cpu <= 32 then 32
        else if shape_cpu <= 48 then 48
        else if shape_cpu <= 64 then 64
        else if shape_cpu <= 80 then 80
        else 96
    Int shape_mem_tier = if shape_memGB <= 16 then 2
        else if shape_memGB <= 32 then 4
        else if shape_memGB <= 64 then 8
        else if shape_memGB <= 128 then 16
        else if shape_memGB <= 256 then 32
        else if shape_memGB <= 384 then 48
        else if shape_memGB <= 512 then 64
        else if shape_memGB <= 640 then 80
        else 96
    Int shape_cores = if shape_cpu_tier >= shape_mem_tier then shape_cpu_tier else shape_mem_tier
    String machine_type = if shape_memGB <= shape_cores then "n2d-highcpu-~{shape_cores}"
        else if shape_memGB <= shape_cores * 4 then "n2d-standard-~{shape_cores}"
        else "n2d-highmem-~{shape_cores}"


    command <<<
    set -euo pipefail

    # faidx writes beside its argument, and the input mount may be read-only
    mkdir -p work
    ln -s ~{referenceGenome} work/genome.fa
    if [[ -f "~{referenceGenome}.fai" ]]; then
        ln -s ~{referenceGenome}.fai work/genome.fa.fai
    else
        samtools faidx work/genome.fa
    fi

    cut -f1 work/genome.fa.fai > fasta_contigs.txt
    samtools view -H ~{inputBAM} | awk '$1=="@SQ"{for(i=2;i<=NF;i++) if ($i ~ /^SN:/) {sub(/^SN:/,"",$i); print $i}}' > bam_contigs.txt

    # fasta ORDER preserved, so the shard order matches what an unfiltered run
    # would have produced
    awk 'NR==FNR{seen[$0]=1; next} ($0 in seen)' bam_contigs.txt fasta_contigs.txt > kept.txt

    if [[ ! -s kept.txt ]]; then
        echo "Error: no reference in ~{referenceGenome} appears in the bam header, so there is nothing to scatter over" >&2
        exit 1
    fi
    paste -sd' ' kept.txt
    >>>

    output {
        String contigs = read_string(stdout())
        Int num_contigs = length(read_lines("kept.txt"))
    }

    runtime {

        predefinedMachineType: machine_type

        preemptible: preemptible_tries
        docker: docker
        cpu: 1
        memory: "2 GiB"
        disks: "local-disk 20 HDD"
    }
}
