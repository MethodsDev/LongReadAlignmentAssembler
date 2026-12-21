version 1.0

import "LRAA_singlecell_tasks.wdl" as SCTasks

workflow FilterGoodCells {
  input {
    String sample_id
    File gene_sparse_tar_gz
    File? isoform_sparse_tar_gz
    File? splice_pattern_sparse_tar_gz
    # Single-nucleus mode: call cells on this matrix (gene_full, intronic reads
    # included) instead of gene_sparse_tar_gz, which is then filtered to the same
    # cells like the isoform and splice-pattern matrices.
    File? gene_full_sparse_tar_gz
    String docker = "us-central1-docker.pkg.dev/methods-dev-lab/lraa/lraa-sc:latest"
    Int memoryGB = 32
    
    # Filter parameters.
    #
    # `seed` seeds the emptyDrops Monte Carlo p-value simulation.  It has a
    # default because an unset seed is what made two runs of one library disagree
    # on 8 of ~15k cells, which Seurat then amplified to 55; a seed that only
    # helps when someone remembers to pass it leaves the pipeline
    # non-reproducible for everyone who does not.  Spelling matches the Seurat
    # subworkflow's `Int seed = 1` -> `--seed`.
    Float fdr_threshold = 0.01
    Int? lower_threshold
    Int seed = 1
  }

  String output_prefix = sample_id + ".genes.filtered"

  call SCTasks.run_filter_good_cells as run_filter_good_cells {
    input:
      gene_sparse_tar_gz = gene_sparse_tar_gz,
      isoform_sparse_tar_gz = isoform_sparse_tar_gz,
      splice_pattern_sparse_tar_gz = splice_pattern_sparse_tar_gz,
      gene_full_sparse_tar_gz = gene_full_sparse_tar_gz,
      output_prefix = output_prefix,
      docker = docker,
      memoryGB = memoryGB,
      fdr_threshold = fdr_threshold,
      seed = seed,
      lower_threshold = lower_threshold
  }

  output {
    File filtered_gene_sparse_tar_gz = run_filter_good_cells.filtered_gene_sparse_tar_gz
    File? filtered_isoform_sparse_tar_gz = run_filter_good_cells.filtered_isoform_sparse_tar_gz
    File? filtered_splice_pattern_sparse_tar_gz = run_filter_good_cells.filtered_splice_pattern_sparse_tar_gz
    File? filtered_gene_full_sparse_tar_gz = run_filter_good_cells.filtered_gene_full_sparse_tar_gz
    File good_cell_barcodes = run_filter_good_cells.good_cell_barcodes
    File filtering_summary = run_filter_good_cells.filtering_summary
  }
}

