version 1.0

import "LRAA_singlecell_tasks.wdl" as SCTasks

workflow Incorporate_gene_symbols {
  input {
    String sample_id
    File reference_gtf
    File? final_gtf
    File final_sc_gene_sparse_tar_gz
    File final_sc_isoform_sparse_tar_gz
    File final_sc_splice_pattern_sparse_tar_gz
    File final_sc_gene_transcript_splicehash_mapping
    # Single-nucleus mode's gene-body matrices: gene_full and its spliced / unspliced /
    # ambiguous parts. Same gene ids as the gene matrix, so named the same way.
    File? final_sc_gene_full_sparse_tar_gz
    File? final_sc_gene_spliced_sparse_tar_gz
    File? final_sc_gene_unspliced_sparse_tar_gz
    File? final_sc_gene_ambiguous_sparse_tar_gz
    String docker = "us-central1-docker.pkg.dev/methods-dev-lab/lraa/lraa-core:latest"
    Int gffcompare_memoryGB = 8
    Int integrate_memoryGB = 16
  }

  if (defined(final_gtf)) {
    call SCTasks.run_gffcompare as run_gffcompare {
      input:
        sample_id = sample_id,
        reference_gtf = reference_gtf,
        query_gtf = select_first([final_gtf]),
        docker = docker,
        memoryGB = gffcompare_memoryGB
    }
  }

  call SCTasks.incorporate_gene_symbols_sc as integrate_symbols {
    input:
      sample_id = sample_id,
      reference_gtf = reference_gtf,
      final_gtf = final_gtf,
      gene_sparse_tar_gz = final_sc_gene_sparse_tar_gz,
      isoform_sparse_tar_gz = final_sc_isoform_sparse_tar_gz,
      splice_pattern_sparse_tar_gz = final_sc_splice_pattern_sparse_tar_gz,
      gene_full_sparse_tar_gz = final_sc_gene_full_sparse_tar_gz,
      gene_spliced_sparse_tar_gz = final_sc_gene_spliced_sparse_tar_gz,
      gene_unspliced_sparse_tar_gz = final_sc_gene_unspliced_sparse_tar_gz,
      gene_ambiguous_sparse_tar_gz = final_sc_gene_ambiguous_sparse_tar_gz,
      id_mappings_tsv = final_sc_gene_transcript_splicehash_mapping,
      gffcompare_tracking = run_gffcompare.tracking,
      docker = docker,
      memoryGB = integrate_memoryGB
  }

  output {
    File? gffcompare_tracking = run_gffcompare.tracking
    File? gffcompare_stats = run_gffcompare.stats
    
    File? updated_gtf_with_gene_symbols = integrate_symbols.updated_gtf
    File updated_id_mappings = integrate_symbols.annotated_id_mappings
    File updated_gene_sparse_tar_gz = integrate_symbols.annotated_gene_sparse_tar_gz
    File updated_isoform_sparse_tar_gz = integrate_symbols.annotated_isoform_sparse_tar_gz
    File updated_splice_pattern_sparse_tar_gz = integrate_symbols.annotated_splice_pattern_sparse_tar_gz
    File? updated_gene_full_sparse_tar_gz = integrate_symbols.annotated_gene_full_sparse_tar_gz
    File? updated_gene_spliced_sparse_tar_gz = integrate_symbols.annotated_gene_spliced_sparse_tar_gz
    File? updated_gene_unspliced_sparse_tar_gz = integrate_symbols.annotated_gene_unspliced_sparse_tar_gz
    File? updated_gene_ambiguous_sparse_tar_gz = integrate_symbols.annotated_gene_ambiguous_sparse_tar_gz
  }
}


