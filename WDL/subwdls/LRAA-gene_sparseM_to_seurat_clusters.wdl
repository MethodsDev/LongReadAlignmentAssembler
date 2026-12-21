version 1.0

import "LRAA_singlecell_tasks.wdl" as SCTasks

workflow GeneSparseM_To_SeuratClusters {
  input {
    String sample_id
    File gene_sparse_tar_gz
    String docker = "us-central1-docker.pkg.dev/methods-dev-lab/lraa/lraa-sc:latest"
    Int memoryGB = 32

    # Seurat parameters (defaults aligned with the Rmd)
    Int min_cells = 10
    Int min_features = 1000
    Float percent_mt_max = 20.0
    String mt_pattern = "^(MT-|mt-|g:(chrM|MT|M):)"
    Int npcs = 12
    Float resolution = 0.6
    Int n_variable_features = 2000
    Int seed = 1

    # Single-nucleus input (gene_full counts, intronic reads included). Variable genes
    # are then ranked within bins of log10 gene span, since intronic reads make long
    # genes look variable; spans come from gene_spans_gtf, the GTF the counted genes
    # were named from. The caller sets min_features (about 1000 for gene_full).
    Boolean nucseq = false
    File? gene_spans_gtf
    Int span_bins = 10

    # Adaptive min_features: when fewer than min_features_min_passing_cells cells, or
    # less than min_features_min_passing_frac of them, pass min_features, it is lowered
    # to their min_features_adaptive_quantile of detected genes (not below
    # min_features_lower_bound) and the choice is written to min_features_tsv. Only for
    # a matrix of called cells or nuclei (the caller sets it).
    Boolean adaptive_min_features = false
    Int min_features_min_passing_cells = 200
    Float min_features_min_passing_frac = 0.5
    Float min_features_adaptive_quantile = 0.10
    Int min_features_lower_bound = 100
  }

  String output_prefix = sample_id + ".genes"

  call SCTasks.run_seurat_from_gene_sparseM as run_seurat {
    input:
      gene_sparse_tar_gz = gene_sparse_tar_gz,
      output_prefix = output_prefix,
      docker = docker,
      memoryGB = memoryGB,
      min_cells = min_cells,
      min_features = min_features,
      percent_mt_max = percent_mt_max,
      mt_pattern = mt_pattern,
      npcs = npcs,
      resolution = resolution,
      n_variable_features = n_variable_features,
      seed = seed,
      nucseq = nucseq,
      gene_spans_gtf = gene_spans_gtf,
      span_bins = span_bins,
      adaptive_min_features = adaptive_min_features,
      min_features_min_passing_cells = min_features_min_passing_cells,
      min_features_min_passing_frac = min_features_min_passing_frac,
      min_features_adaptive_quantile = min_features_adaptive_quantile,
      min_features_lower_bound = min_features_lower_bound
  }

  output {
    File seurat_rds_initial = run_seurat.seurat_rds_initial
    File seurat_rds = run_seurat.seurat_rds
    File umap_pdf = run_seurat.umap_pdf
    File umap_with_clusters_tsv = run_seurat.umap_with_clusters_tsv
    File cluster_assignments_tsv = run_seurat.cluster_assignments_tsv
    File? gene_spans_tsv = run_seurat.gene_spans_tsv
    File? variable_features_tsv = run_seurat.variable_features_tsv
    File? min_features_tsv = run_seurat.min_features_tsv
  }
}

