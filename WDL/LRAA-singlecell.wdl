version 1.0

##########################################################################################
# LRAA single-cell workflow: DEPRECATED compatibility wrapper, kept for one release.
##########################################################################################
#
# Single-cell mode is now part of LRAA.wdl: run workflow LRAA_wf with
# single_cell = true (see the single-cell inputs there and
# docs/LRAA_single_cell_methods.md). This file only calls it, so that method configs
# written for LRAA-singlecell keep running while they are moved over. It will be
# removed in the next release.
#
# What it does: ONE LRAA run over the whole library (de novo, ref-guided with
# initial_annot_gtf, or quant-only with quant_only = true), then the cell matrices,
# the empty-droplet filter and Seurat clusters (or precomputed_cluster_assignments_tsv),
# per-cluster pseudobulk split from that same run's quant, gene symbols and the rDNA mask
# bed. This is the former "basic" mode, plus the per-cluster pseudobulk.
#
# Cluster-guided isoform discovery (single_cell_pipe_mode = "cluster-guided") has been
# REMOVED. Asking for it stops the run before any LRAA task starts, with a message; to
# reproduce an earlier cluster-guided result use LRAA v0.54.0 (Dockstore version
# LRAA_v0.54.0, images :0.54.0). precomputed_init_gtf / precomputed_init_quant_tracking
# are refused the same way: quantify against an earlier GTF with quant_only = true and
# initial_annot_gtf instead.
#
# Inputs that only steered cluster-guided discovery are still declared, so a method
# config that sets them is accepted, but they have no effect: cluster_config_update_json,
# merge_config_update_json, min_cells_for_cluster_discovery,
# min_fraction_cells_cluster_guided, cluster_partition_workers, scattering_per_cluster,
# scattering_final_quant, cpu_chunk_plan, memoryGB_chunk_plan, memoryGBmergeGTFs,
# memoryGBquantFinal, memoryGBscSparseMatrices.
#
# Outputs: the init_* outputs are the one LRAA run's results (as in former basic mode),
# with their former names. The final_* and prelim_* outputs of cluster-guided mode are
# gone and are NOT aliased to the pooled results, so a config that still maps them gets
# nulls rather than pooled data under a cluster-guided name. The per-cluster pseudobulk
# comes out as sc_cluster_exprs_tar, sc_cluster_read_partition and cluster_*_matrix.
##########################################################################################

import "LRAA.wdl" as LRAA

workflow LRAA_singlecell_wf {
  input {
    String sample_id
    File referenceGenome
    File inputBAM

    # Optional: guide discovery with an annotation (or, with quant_only, the annotation
    # to quantify against)
    File? initial_annot_gtf

    # Only "basic" is accepted. "cluster-guided" stops the run (see the header).
    String single_cell_pipe_mode = "basic"
    Boolean quant_only = false

    # Single-nucleus mode; see LRAA.wdl sc_nucseq.
    Boolean sc_nucseq = false
    # Immune genes (immunoglobulin, T-cell receptor, MHC) recognized in
    # initial_annot_gtf are masked from isoform analysis and counted separately
    # (docs/count_only_immune_genes.md). In de novo runs, which have no annotation,
    # LRAA uses the immune gene set bundled for genome_build. Unset: on when
    # genome_build has immune genes (human, mouse).
    Boolean? count_only_immune_genes
    # LRAA.wdl genome_build: human-GRCh38, mouse-GRCm39, mouse-GRCm38,
    # arabidopsis-TAIR10, or none (synthetic or targeted references, other assemblies).
    String genome_build = "human-GRCh38"
    Int min_features_nucseq = 1000
    Int min_features_nucseq_min_passing_cells = 200
    Float min_features_nucseq_min_passing_frac = 0.5
    Float min_features_nucseq_adaptive_quantile = 0.10
    Int min_features_nucseq_lower_bound = 100

    Boolean HiFi = false
    String oversimplify = "chrM"
    File? polyA_known
    String main_chromosomes = ""
    # LRAA.wdl partition_workers for the one full-library partition
    Int initial_partition_workers = 2
    String? region
    Boolean rescue_unassigned_reads_via_transcriptome_alignment = true
    Boolean no_weight_reads_by_3prime_agreement = false
    # LRAA.wdl config_update_json
    String? init_config_update_json
    Int? num_total_reads

    # Chunk geometry; the *_init pair wins when given (as before).
    Float? approx_MB_per_cut
    Float? approx_MB_per_cut_wiggle_window
    Float? approx_MB_per_cut_init
    Float? approx_MB_per_cut_wiggle_window_init
    # An existing cut plan (LRAA.wdl internal_chunk_plan); ignored with scattering_init = "off"
    File? chunk_plan
    # LRAA.wdl scattering
    String scattering_init = "by_chromosome"

    # Refused (see the header)
    File? precomputed_init_quant_tracking
    File? precomputed_init_gtf
    # LRAA.wdl cell_clusters_tsv: skips the empty-droplet filter and Seurat
    File? precomputed_cluster_assignments_tsv

    String cell_barcode_tag = "CB"
    String read_umi_tag = "XM"

    Int cpu = 5
    Int? cpuScattered
    # The one LRAA run's cpu / memory when given (else cpu / memoryGB)
    Int? cpuInit
    Int? memoryGBInit
    Int? memoryGB
    Int? memoryGBPerWorkerScattered
    Int? chunkMakeChunksCpu
    Int? chunkMakeChunksMemoryGB
    Int? chunkCpu
    Int? chunkMemoryGB
    Int? chunkMergeCpu
    Int? chunkMergeMemoryGB
    Int memoryGBbuildSparseMatrices = 64
    Int memoryGBFilterCells = 32
    Int memoryGBSeurat = 32
    Boolean sc_sparse_from_shards = true
    String sparseMatrixCsvEngine = "direct"
    Int sparseMatrixGzipLevel = 1
    Int diskSizeGB = 256
    String docker = "us-central1-docker.pkg.dev/methods-dev-lab/lraa/lraa-core:latest"
    String docker_sc = "us-central1-docker.pkg.dev/methods-dev-lab/lraa/lraa-sc:latest"
    Boolean emit_rdna_mask_bed = true

    # Seurat
    Int min_cells = 10
    Int min_features = 1000
    Float percent_mt_max = 20.0
    String mt_pattern = "^(MT-|mt-|g:(chrM|MT|M):)"
    Int npcs = 12
    Float resolution = 0.6
    Int n_variable_features = 2000
    Int seed = 1

    # Empty-droplet filter
    Boolean enable_filter_good_cells = true
    Float fdr_threshold = 0.01
    Int? lower_threshold
    Int filter_seed = 1
    String emptydrops_alpha = "Inf"
    Float? emptydrops_retain

    File? ref_annot_gtf_source_gene_symbols

    # ---- Accepted and ignored: cluster-guided discovery only (see the header) ----
    String? cluster_config_update_json
    String? merge_config_update_json
    Int? min_cells_for_cluster_discovery
    Float? min_fraction_cells_cluster_guided
    Int? cluster_partition_workers
    String? scattering_per_cluster
    String? scattering_final_quant
    Int? cpu_chunk_plan
    Int? memoryGB_chunk_plan
    Int? memoryGBmergeGTFs
    Int? memoryGBquantFinal
    Int? memoryGBscSparseMatrices
  }

  # Stops the run, before any LRAA task, on what this wrapper no longer does.
  call check_singlecell_wrapper_inputs {
    input:
      single_cell_pipe_mode = single_cell_pipe_mode,
      has_precomputed_init = defined(precomputed_init_gtf) || defined(precomputed_init_quant_tracking),
      docker = docker
  }

  # validate_scattering in LRAA.wdl refuses a plan with scattering = "off"; the former
  # workflow passed its plan only to a scattered run, so this does too.
  if (scattering_init != "off") {
    File? run_chunk_plan = chunk_plan
  }

  if (check_singlecell_wrapper_inputs.ok) {
    call LRAA.LRAA_wf as LRAA_sc {
      input:
        sample_id = sample_id,
        referenceGenome = referenceGenome,
        inputBAM = inputBAM,
        annot_gtf = initial_annot_gtf,
        quant_only = quant_only,
        single_cell = true,
        sc_nucseq = sc_nucseq,
        min_features_nucseq = min_features_nucseq,
        min_features_nucseq_min_passing_cells = min_features_nucseq_min_passing_cells,
        min_features_nucseq_min_passing_frac = min_features_nucseq_min_passing_frac,
        min_features_nucseq_adaptive_quantile = min_features_nucseq_adaptive_quantile,
        min_features_nucseq_lower_bound = min_features_nucseq_lower_bound,
        cell_clusters_tsv = precomputed_cluster_assignments_tsv,
        HiFi = HiFi,
        oversimplify = oversimplify,
        polyA_known = polyA_known,
        main_chromosomes = main_chromosomes,
        region = region,
        partition_workers = initial_partition_workers,
        # this workflow never surfaced the normalized splice-graph BAM
        retain_normalized_splice_graph_bam = false,
        rescue_unassigned_reads_via_transcriptome_alignment = rescue_unassigned_reads_via_transcriptome_alignment,
        no_weight_reads_by_3prime_agreement = no_weight_reads_by_3prime_agreement,
        config_update_json = init_config_update_json,
        # Immune genes are recognized in initial_annot_gtf, which is also the annotation
        # every step masks them by (count_only_genes_gtf); de novo runs use the bundled set.
        count_only_immune_genes = count_only_immune_genes,
        count_only_genes_gtf = initial_annot_gtf,
        genome_build = genome_build,
        num_total_reads = num_total_reads,
        cell_barcode_tag = cell_barcode_tag,
        read_umi_tag = read_umi_tag,
        scattering = scattering_init,
        sc_sparse_from_shards = sc_sparse_from_shards,
        internal_chunk_plan = run_chunk_plan,
        # LRAA.wdl takes 0 for "unset"
        approx_MB_per_cut = select_first([approx_MB_per_cut_init, approx_MB_per_cut, 0.0]),
        approx_MB_per_cut_wiggle_window = select_first([approx_MB_per_cut_wiggle_window_init, approx_MB_per_cut_wiggle_window, 0.0]),
        cpu = select_first([cpuInit, cpu]),
        cpuScattered = cpuScattered,
        memoryGB = if defined(memoryGBInit) then memoryGBInit else memoryGB,
        memoryGBPerWorkerScattered = memoryGBPerWorkerScattered,
        chunkMakeChunksCpu = chunkMakeChunksCpu,
        chunkMakeChunksMemoryGB = chunkMakeChunksMemoryGB,
        chunkCpu = chunkCpu,
        chunkMemoryGB = chunkMemoryGB,
        chunkMergeCpu = chunkMergeCpu,
        chunkMergeMemoryGB = chunkMergeMemoryGB,
        memoryGBbuildSparseMatrices = memoryGBbuildSparseMatrices,
        memoryGBFilterCells = memoryGBFilterCells,
        memoryGBSeurat = memoryGBSeurat,
        sparseMatrixCsvEngine = sparseMatrixCsvEngine,
        sparseMatrixGzipLevel = sparseMatrixGzipLevel,
        diskSizeGB = diskSizeGB,
        docker = docker,
        docker_sc = docker_sc,
        emit_rdna_mask_bed = emit_rdna_mask_bed,
        min_cells = min_cells,
        min_features = min_features,
        percent_mt_max = percent_mt_max,
        mt_pattern = mt_pattern,
        npcs = npcs,
        resolution = resolution,
        n_variable_features = n_variable_features,
        seed = seed,
        enable_filter_good_cells = enable_filter_good_cells,
        fdr_threshold = fdr_threshold,
        lower_threshold = lower_threshold,
        filter_seed = filter_seed,
        emptydrops_alpha = emptydrops_alpha,
        emptydrops_retain = emptydrops_retain,
        ref_annot_gtf_source_gene_symbols = ref_annot_gtf_source_gene_symbols
    }
  }

  output {
    String? cap_calibration_json = LRAA_sc.capCalibrationJson
    Array[File] cap_calibration_report = select_first([LRAA_sc.capCalibrationReport, []])

    # The one LRAA run (former basic mode's init_* outputs)
    File? init_quant_expr = LRAA_sc.mergedQuantExpr
    File? init_quant_tracking = LRAA_sc.mergedQuantTracking
    File? init_gtf = LRAA_sc.mergedGTF
    File? init_splice_pattern_collapsed_gtf = LRAA_sc.splicePatternCollapsedGTF
    File? init_splice_pattern_collapsed_merge_report = LRAA_sc.splicePatternCollapsedMergeReport
    File? init_splice_pattern_collapsed_gene_conflicts = LRAA_sc.splicePatternCollapsedGeneConflicts
    File? init_TSS_bed = LRAA_sc.tssBed
    File? init_PolyA_bed = LRAA_sc.polyaBed
    File? init_read_assignment_summary = LRAA_sc.sc_read_assignment_summary
    # the chunk_plan input when given, else the cuts the run chose
    File? shared_chunk_plan = if defined(chunk_plan) then chunk_plan else LRAA_sc.gatheredChunkPlan

    File? init_sc_gene_sparse_tar_gz = LRAA_sc.sc_gene_sparse_tar_gz
    File? init_sc_isoform_sparse_tar_gz = LRAA_sc.sc_isoform_sparse_tar_gz
    File? init_sc_splice_pattern_sparse_tar_gz = LRAA_sc.sc_splice_pattern_sparse_tar_gz
    File? init_sc_gene_transcript_splicehash_mapping = LRAA_sc.sc_gene_transcript_splicehash_mapping

    # sc_nucseq only
    File? init_gene_body_tracking = LRAA_sc.mergedGeneBodyTracking
    File? init_sc_gene_full_sparse_tar_gz = LRAA_sc.sc_gene_full_sparse_tar_gz
    File? init_sc_gene_spliced_sparse_tar_gz = LRAA_sc.sc_gene_spliced_sparse_tar_gz
    File? init_sc_gene_unspliced_sparse_tar_gz = LRAA_sc.sc_gene_unspliced_sparse_tar_gz
    File? init_sc_gene_ambiguous_sparse_tar_gz = LRAA_sc.sc_gene_ambiguous_sparse_tar_gz
    File? init_gene_body_cell_stats = LRAA_sc.sc_gene_body_cell_stats
    File? init_gene_body_strand_check = LRAA_sc.sc_gene_body_strand_check

    File? filtered_gene_sparse_tar_gz = LRAA_sc.sc_filtered_gene_sparse_tar_gz
    File? filtered_isoform_sparse_tar_gz = LRAA_sc.sc_filtered_isoform_sparse_tar_gz
    File? filtered_splice_pattern_sparse_tar_gz = LRAA_sc.sc_filtered_splice_pattern_sparse_tar_gz
    File? filtered_gene_full_sparse_tar_gz = LRAA_sc.sc_filtered_gene_full_sparse_tar_gz
    File? good_cell_barcodes = LRAA_sc.sc_good_cell_barcodes
    File? filtering_summary = LRAA_sc.sc_filtering_summary
    File? emptydrops_table = LRAA_sc.sc_emptydrops_table

    File? seurat_umap_pdf = LRAA_sc.seurat_umap_pdf
    File? seurat_umap_with_clusters_tsv = LRAA_sc.seurat_umap_with_clusters_tsv
    File? seurat_rds_initial = LRAA_sc.seurat_rds_initial
    File? seurat_rds = LRAA_sc.seurat_rds
    File? seurat_cluster_assignments = LRAA_sc.seurat_cluster_assignments
    File? seurat_gene_spans_tsv = LRAA_sc.seurat_gene_spans_tsv
    File? seurat_variable_features_tsv = LRAA_sc.seurat_variable_features_tsv
    File? seurat_min_features = LRAA_sc.seurat_min_features

    File? rdna_mask_bed = LRAA_sc.rdna_mask_bed

    # Per-cluster pseudobulk, split from the one run's quant (new names: these are not
    # the former final_* cluster-guided outputs)
    File? sc_cluster_exprs_tar = LRAA_sc.sc_cluster_exprs_tar
    File? sc_cluster_read_partition = LRAA_sc.sc_cluster_read_partition
    File? cluster_gene_counts_matrix = LRAA_sc.cluster_gene_counts_matrix
    File? cluster_gene_TPM_matrix = LRAA_sc.cluster_gene_TPM_matrix
    File? cluster_isoform_counts_matrix = LRAA_sc.cluster_isoform_counts_matrix
    File? cluster_isoform_TPM_matrix = LRAA_sc.cluster_isoform_TPM_matrix
    File? cluster_isoform_counts_forDiffIsoUsage = LRAA_sc.cluster_isoform_counts_forDiffIsoUsage

    File? incl_gene_symbols_gffcompare_tracking = LRAA_sc.incl_gene_symbols_gffcompare_tracking
    File? incl_gene_symbols_gffcompare_stats = LRAA_sc.incl_gene_symbols_gffcompare_stats
    File? incl_gene_symbols_updated_gtf = LRAA_sc.incl_gene_symbols_updated_gtf
    File? incl_gene_symbols_updated_id_mappings = LRAA_sc.incl_gene_symbols_updated_id_mappings
    File? incl_gene_symbols_gene_sparse_tar_gz = LRAA_sc.incl_gene_symbols_gene_sparse_tar_gz
    File? incl_gene_symbols_isoform_sparse_tar_gz = LRAA_sc.incl_gene_symbols_isoform_sparse_tar_gz
    File? incl_gene_symbols_splice_pattern_sparse_tar_gz = LRAA_sc.incl_gene_symbols_splice_pattern_sparse_tar_gz
    File? incl_gene_symbols_gene_full_sparse_tar_gz = LRAA_sc.incl_gene_symbols_gene_full_sparse_tar_gz
    File? incl_gene_symbols_gene_spliced_sparse_tar_gz = LRAA_sc.incl_gene_symbols_gene_spliced_sparse_tar_gz
    File? incl_gene_symbols_gene_unspliced_sparse_tar_gz = LRAA_sc.incl_gene_symbols_gene_unspliced_sparse_tar_gz
    File? incl_gene_symbols_gene_ambiguous_sparse_tar_gz = LRAA_sc.incl_gene_symbols_gene_ambiguous_sparse_tar_gz
  }
}


task check_singlecell_wrapper_inputs {
  # Fails, with a message, on the inputs this wrapper no longer supports.
  input {
    String single_cell_pipe_mode
    Boolean has_precomputed_init
    String docker
  }
  command <<<
    set -euo pipefail
    mode="~{single_cell_pipe_mode}"
    if [[ "$mode" == "cluster-guided" ]]; then
      echo "ERROR: single_cell_pipe_mode = cluster-guided is no longer supported: cluster-guided isoform discovery was removed after LRAA v0.54.0. Single-cell mode is one LRAA run over the whole library (LRAA.wdl, single_cell = true), with per-cluster pseudobulk split from its quant. To reproduce an earlier cluster-guided result, run LRAA v0.54.0 (Dockstore version LRAA_v0.54.0)." >&2
      exit 1
    fi
    if [[ "$mode" != "basic" ]]; then
      echo "ERROR: single_cell_pipe_mode must be basic (got '$mode')." >&2
      exit 1
    fi
    if [[ "~{has_precomputed_init}" == "true" ]]; then
      echo "ERROR: precomputed_init_gtf / precomputed_init_quant_tracking are no longer supported. To quantify cells against an earlier GTF, set quant_only = true and initial_annot_gtf to that GTF." >&2
      exit 1
    fi
  >>>
  output {
    Boolean ok = true
  }
  runtime {
    docker: docker
    cpu: 1
    memory: "1 GiB"
    disks: "local-disk 10 HDD"
    preemptible: 3
  }
}
