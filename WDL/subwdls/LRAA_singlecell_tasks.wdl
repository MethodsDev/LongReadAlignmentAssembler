version 1.0

# Tasks of LRAA.wdl's single-cell mode (single_cell = true): cell filtering, Seurat
# clustering, gene-symbol naming, per-cluster pseudobulk from the pooled quant, the
# read-assignment collation, the rDNA mask bed and a tar helper. Tasks only, no
# workflow: LRAA.wdl calls them directly, so the single-cell pipeline is one workflow
# (LRAA_wf) and its imports.


task run_filter_good_cells {
  input {
    Int preemptible_tries = 3
    File gene_sparse_tar_gz
    File? isoform_sparse_tar_gz
    File? splice_pattern_sparse_tar_gz
    File? gene_full_sparse_tar_gz
    String output_prefix
    String docker
    Int memoryGB = 32
    Float fdr_threshold
    Int seed
    Int? lower_threshold
    # emptyDrops alpha, passed explicitly: a number, "Inf" (default), or "estimate"
    String emptydrops_alpha = "Inf"
    # emptyDrops retain; unset: the DropletUtils barcodeRanks knee
    Float? emptydrops_retain
  }

  Int disksize = 50 + ceil(2 * (size(gene_sparse_tar_gz, "GB") + size(isoform_sparse_tar_gz, "GB") + size(splice_pattern_sparse_tar_gz, "GB") + size(gene_full_sparse_tar_gz, "GB")))
    # Machine shape (v0.47.1, generated text, identical in every N2D task). cpu: and memory:
    # stay as they are, so miniwdl's reservations do not change; this only names the Terra VM
    # (miniwdl ignores predefinedMachineType). N2D rather than C3D because the task uses at most
    # 2 cores, and C3D has no 2-core shape, or stays on an HDD disk, and Compute Engine docs
    # appear not to offer pd-standard on C3D (unprobed).
    Int shape_cpu = 1
    Int shape_memGB = memoryGB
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
    set -ex

    # Extract gene sparse matrix into a fixed directory name
    mkdir gene-sparseM-input
    tar -xzf ~{gene_sparse_tar_gz} --no-same-owner --strip-components=1 -C gene-sparseM-input

    # Create output directory for filtered gene matrix
    mkdir gene-sparseM-filtered

    # The matrix emptyDrops calls cells on: the gene matrix, or in single-nucleus mode
    # gene_full, with the gene matrix then filtered to its cells.
    BASIS_DIR=gene-sparseM-input
    BASIS_OUT=gene-sparseM-filtered
    GENE_ARGS=""
    if [ -n "~{gene_full_sparse_tar_gz}" ]; then
      mkdir gene_full-sparseM-input gene_full-sparseM-filtered
      tar -xzf ~{gene_full_sparse_tar_gz} --no-same-owner --strip-components=1 -C gene_full-sparseM-input
      BASIS_DIR=gene_full-sparseM-input
      BASIS_OUT=gene_full-sparseM-filtered
      GENE_ARGS="--gene_matrix_dir gene-sparseM-input --gene_output_dir gene-sparseM-filtered"
    fi

    # Prepare optional arguments for isoform and splice pattern matrices
    ISOFORM_ARGS=""
    SPLICE_PATTERN_ARGS=""

    # Extract and prepare isoform matrix if provided
    if [ -n "~{isoform_sparse_tar_gz}" ] && [ "~{isoform_sparse_tar_gz}" != "" ]; then
      mkdir isoform-sparseM-input
      tar -xzf ~{isoform_sparse_tar_gz} --no-same-owner --strip-components=1 -C isoform-sparseM-input
      mkdir isoform-sparseM-filtered
      ISOFORM_ARGS="--isoform_matrix_dir isoform-sparseM-input --isoform_output_dir isoform-sparseM-filtered"
    fi

    # Extract and prepare splice pattern matrix if provided
    if [ -n "~{splice_pattern_sparse_tar_gz}" ] && [ "~{splice_pattern_sparse_tar_gz}" != "" ]; then
      mkdir splice_pattern-sparseM-input
      tar -xzf ~{splice_pattern_sparse_tar_gz} --no-same-owner --strip-components=1 -C splice_pattern-sparseM-input
      mkdir splice_pattern-sparseM-filtered
      SPLICE_PATTERN_ARGS="--splice_pattern_matrix_dir splice_pattern-sparseM-input --splice_pattern_output_dir splice_pattern-sparseM-filtered"
    fi

    # Run the filter_good_cells.R script
    filter_good_cells.R \
      --matrix_dir ${BASIS_DIR} \
      --output_dir ${BASIS_OUT} \
      --fdr_threshold ~{fdr_threshold} \
      --seed ~{seed} \
      ~{if defined(lower_threshold) then "--lower " + lower_threshold else ""} \
      --alpha "~{emptydrops_alpha}" \
      ~{if defined(emptydrops_retain) then "--retain " + emptydrops_retain else ""} \
      --emptydrops_table ~{output_prefix}.emptyDrops.tsv.gz \
      ${ISOFORM_ARGS} \
      ${SPLICE_PATTERN_ARGS} \
      ${GENE_ARGS} \
      > filter_good_cells.log 2>&1 || {
        echo "filter_good_cells.R failed; tailing log" >&2
        tail -n 200 filter_good_cells.log >&2
        exit 1
      }

    # Extract the good cell barcodes to a standalone file
    zcat ${BASIS_OUT}/barcodes.tsv.gz > ~{output_prefix}.good_cell_barcodes.txt

    # The gene matrix's directory carries the summary whichever matrix called the cells
    if [ ! -f gene-sparseM-filtered/filtering_summary.tsv ]; then
      cp ${BASIS_OUT}/filtering_summary.tsv gene-sparseM-filtered/
    fi

    # Tar and compress the filtered sparse matrix directory
    tar -czf ~{output_prefix}.gene-sparseM.tar.gz gene-sparseM-filtered

    # Copy the summary file to the expected output location
    cp ${BASIS_OUT}/filtering_summary.tsv ~{output_prefix}.filtering_summary.tsv

    if [ -d gene_full-sparseM-filtered ]; then
      tar -czf ~{output_prefix}.gene_full-sparseM.tar.gz gene_full-sparseM-filtered
    fi

    # Tar and compress the filtered isoform matrix if it was processed
    if [ -d isoform-sparseM-filtered ]; then
      tar -czf ~{output_prefix}.isoform-sparseM.tar.gz isoform-sparseM-filtered
    fi

    # Tar and compress the filtered splice pattern matrix if it was processed
    if [ -d splice_pattern-sparseM-filtered ]; then
      tar -czf ~{output_prefix}.splice_pattern-sparseM.tar.gz splice_pattern-sparseM-filtered
    fi
  >>>

  output {
    File filtered_gene_sparse_tar_gz = "~{output_prefix}.gene-sparseM.tar.gz"
    File? filtered_isoform_sparse_tar_gz = "~{output_prefix}.isoform-sparseM.tar.gz"
    File? filtered_splice_pattern_sparse_tar_gz = "~{output_prefix}.splice_pattern-sparseM.tar.gz"
    File? filtered_gene_full_sparse_tar_gz = "~{output_prefix}.gene_full-sparseM.tar.gz"
    File good_cell_barcodes = "~{output_prefix}.good_cell_barcodes.txt"
    File filtering_summary = "~{output_prefix}.filtering_summary.tsv"
    File emptydrops_table = "~{output_prefix}.emptyDrops.tsv.gz"
  }

  runtime {

      predefinedMachineType: machine_type

      preemptible: preemptible_tries
    docker: docker
    memory: memoryGB + " GB"
    disks: "local-disk " + disksize + " SSD"
  }
}


task run_seurat_from_gene_sparseM {
  input {
    Int preemptible_tries = 3
    File gene_sparse_tar_gz
    String output_prefix
    String docker
    Int memoryGB = 32

    Int min_cells
    Int min_features
    Float percent_mt_max
    String mt_pattern
    Int npcs
    Float resolution
    Int n_variable_features
    Int seed
    Boolean nucseq = false
    File? gene_spans_gtf
    Int span_bins = 10
    Boolean adaptive_min_features = false
    Int min_features_min_passing_cells = 200
    Float min_features_min_passing_frac = 0.5
    Float min_features_adaptive_quantile = 0.10
    Int min_features_lower_bound = 100
  }

  Int disksize = 50 + ceil(2 * size(gene_sparse_tar_gz, "GB"))
    # Machine shape (v0.47.1, generated text, identical in every C3D task). cpu: and memory:
    # stay as they are, so miniwdl's reservations do not change; this only names the Terra VM
    # (miniwdl ignores predefinedMachineType). The command's thread count stays on the
    # requested cpu even when the shape has more cores. Batch rejects 8 GiB on c3d-highcpu-4
    # (7.5 GiB passes), hence 7 for that tier: such a request steps up to c3d-standard-4.
    Int shape_cpu = 4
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
    set -ex

    # Extract gene sparse matrix into a fixed directory name
    mkdir gene-sparseM
    tar -xzf ~{gene_sparse_tar_gz} --no-same-owner --strip-components=1 -C gene-sparseM

    NUCSEQ_ARGS=""
    if [[ "~{nucseq}" == "true" ]]; then
      gtf_gene_spans.py --gtf ~{gene_spans_gtf} --output ~{output_prefix}.gene_spans.tsv
      NUCSEQ_ARGS="--nucseq --gene_spans ~{output_prefix}.gene_spans.tsv --span_bins ~{span_bins}"
    fi

    ADAPTIVE_ARGS=""
    if [[ "~{adaptive_min_features}" == "true" ]]; then
      ADAPTIVE_ARGS="--adaptive_min_features --min_passing_cells ~{min_features_min_passing_cells} --min_passing_frac ~{min_features_min_passing_frac} --adaptive_quantile ~{min_features_adaptive_quantile} --min_features_lower_bound ~{min_features_lower_bound}"
    fi

    # Run the Seurat pipeline script (executable on PATH)
    gene_sparseM_to_seurat_clusters_and_umap.R \
      --sparseM_dir gene-sparseM \
      --output_prefix ~{output_prefix} \
      --min_cells ~{min_cells} \
      --min_features ~{min_features} \
      --percent_mt_max ~{percent_mt_max} \
      --mt_pattern '~{mt_pattern}' \
      --npcs ~{npcs} \
      --resolution ~{resolution} \
      --n_variable_features ~{n_variable_features} \
      --seed ~{seed} \
      ${NUCSEQ_ARGS} \
      ${ADAPTIVE_ARGS} \
      > seurat_run.log 2>&1 || {
        echo "Seurat script failed; tailing log" >&2
        tail -n 200 seurat_run.log >&2
        exit 1
      }
  >>>

  output {
    File seurat_rds_initial = "~{output_prefix}-seurat_obj.initial.rds"
    File seurat_rds = "~{output_prefix}-seurat_obj.rds"
    File umap_pdf = "~{output_prefix}-umap.pdf"
    File umap_with_clusters_tsv = "~{output_prefix}-cell_cluster_assignments.wUMAP.tsv"
    File cluster_assignments_tsv = "~{output_prefix}-cell_cluster_assignments.tsv"
    File? gene_spans_tsv = "~{output_prefix}.gene_spans.tsv"
    File? variable_features_tsv = "~{output_prefix}-variable_features.length_aware.tsv"
    File? min_features_tsv = "~{output_prefix}-min_features.tsv"
  }

  runtime {

      predefinedMachineType: machine_type

      preemptible: preemptible_tries
    docker: docker
    cpu: 4
    memory: "~{memoryGB} GiB"
    disks: "local-disk ~{disksize} SSD"
  }
}


task run_gffcompare {
  input {
    Int preemptible_tries = 3
    String sample_id
    File reference_gtf
    File query_gtf
    String docker
    Int memoryGB = 8
  }

  Int disksize = 20 + ceil(2 * (size(reference_gtf, "GB") + size(query_gtf, "GB")))
  String output_prefix = "~{sample_id}.gffcmp"
    # Machine shape (v0.47.1, generated text, identical in every N2D task). cpu: and memory:
    # stay as they are, so miniwdl's reservations do not change; this only names the Terra VM
    # (miniwdl ignores predefinedMachineType). N2D rather than C3D because the task uses at most
    # 2 cores, and C3D has no 2-core shape, or stays on an HDD disk, and Compute Engine docs
    # appear not to offer pd-standard on C3D (unprobed).
    Int shape_cpu = 2
    Int shape_memGB = memoryGB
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

    # Prepare reference annotation (ensure uncompressed)
    if [[ "~{reference_gtf}" == *.gz ]]; then
      gunzip -c ~{reference_gtf} > reference.gtf
    else
      cp ~{reference_gtf} reference.gtf
    fi

    # Prepare query GTF (ensure uncompressed)
    if [[ "~{query_gtf}" == *.gz ]]; then
      gunzip -c ~{query_gtf} > query.gtf
    else
      cp ~{query_gtf} query.gtf
    fi

    gffcompare -r reference.gtf -o ~{output_prefix} query.gtf > gffcompare.log 2>&1 || {
      echo "gffcompare failed; tailing log" >&2
      tail -n 200 gffcompare.log >&2
      exit 1
    }

    mv ~{output_prefix} ~{output_prefix}.stats
    mv gffcompare.log ~{output_prefix}.gffcompare.log
    
  >>>

  output {
    File tracking = "~{output_prefix}.tracking"
    File stats = "~{output_prefix}.stats"
    File log = "~{output_prefix}.gffcompare.log"
  }

  runtime {

      predefinedMachineType: machine_type

      preemptible: preemptible_tries
    docker: docker
    cpu: 2
    memory: "~{memoryGB} GiB"
    disks: "local-disk ~{disksize} SSD"
  }
}


task incorporate_gene_symbols_sc {
  input {
    Int preemptible_tries = 3
    String sample_id
    File reference_gtf
    File? final_gtf
    File gene_sparse_tar_gz
    File isoform_sparse_tar_gz
    File splice_pattern_sparse_tar_gz
    File? gene_full_sparse_tar_gz
    File? gene_spliced_sparse_tar_gz
    File? gene_unspliced_sparse_tar_gz
    File? gene_ambiguous_sparse_tar_gz
    File id_mappings_tsv
    File? gffcompare_tracking
    String docker
    Int memoryGB = 16
  }

  Int disksize = 50 + ceil(2 * (size(gene_sparse_tar_gz, "GB") + size(isoform_sparse_tar_gz, "GB") + size(splice_pattern_sparse_tar_gz, "GB")
      + size(gene_full_sparse_tar_gz, "GB") + size(gene_spliced_sparse_tar_gz, "GB") + size(gene_unspliced_sparse_tar_gz, "GB") + size(gene_ambiguous_sparse_tar_gz, "GB")))

  # "." rather than "^": this File crosses task/workflow boundaries and Apptainer's
  # --bind spec parser mis-splits paths containing a literal "^" (Docker is unaffected).
  String gene_sparse_tar_out = "~{sample_id}.withGeneSymbols.gene-sparseM.tar.gz"
  String isoform_sparse_tar_out = "~{sample_id}.withGeneSymbols.isoform-sparseM.tar.gz"
  String splice_sparse_tar_out = "~{sample_id}.withGeneSymbols.splice_pattern-sparseM.tar.gz"
  String updated_gtf_out = "~{sample_id}.withGeneSymbols.gtf"
  String updated_mapping_out = "~{sample_id}.gene_transcript_splicehashcode.withGeneSymbols.tsv"
    # Machine shape (v0.47.1, generated text, identical in every N2D task). cpu: and memory:
    # stay as they are, so miniwdl's reservations do not change; this only names the Terra VM
    # (miniwdl ignores predefinedMachineType). N2D rather than C3D because the task uses at most
    # 2 cores, and C3D has no 2-core shape, or stays on an HDD disk, and Compute Engine docs
    # appear not to offer pd-standard on C3D (unprobed).
    Int shape_cpu = 2
    Int shape_memGB = memoryGB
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
  set -x

    # Ensure reference GTF is plain text
    if [[ "~{reference_gtf}" == *.gz ]]; then
      gunzip -c ~{reference_gtf} > reference.gtf
    else
      cp ~{reference_gtf} reference.gtf
    fi

    ~{if defined(final_gtf) then 
      "# Ensure final GTF is plain text and work on a local copy\n" +
      "    if [[ \"~{final_gtf}\" == *.gz ]]; then\n" +
      "      gunzip -c ~{final_gtf} > final.gtf\n" +
      "    else\n" +
      "      cp ~{final_gtf} final.gtf\n" +
      "    fi"
      else ""}

    cp ~{id_mappings_tsv} id_mappings.tsv
    cp ~{gene_sparse_tar_gz} gene_sparse.tar.gz
    cp ~{isoform_sparse_tar_gz} isoform_sparse.tar.gz
    cp ~{splice_pattern_sparse_tar_gz} splice_sparse.tar.gz

    set +o pipefail  # allow tar|head probing without SIGPIPE failures under pipefail
    gene_dir=$(tar -tzf gene_sparse.tar.gz | head -1 | cut -d/ -f1 | sed 's@^\./@@')
    isoform_dir=$(tar -tzf isoform_sparse.tar.gz | head -1 | cut -d/ -f1 | sed 's@^\./@@')
    splice_dir=$(tar -tzf splice_sparse.tar.gz | head -1 | cut -d/ -f1 | sed 's@^\./@@')
    set -o pipefail

    tar -xzf gene_sparse.tar.gz --no-same-owner
    tar -xzf isoform_sparse.tar.gz --no-same-owner
    tar -xzf splice_sparse.tar.gz --no-same-owner

    if [[ -z "${gene_dir}" || -z "${isoform_dir}" || -z "${splice_dir}" ]]; then
      echo "Failed to determine sparse matrix directory names from tarballs" >&2
      exit 1
    fi

    # Gene-body matrices (single-nucleus mode), each named like the gene matrix and
    # re-tarred under its own level name.
    gene_body_dirs=()
    for spec in "gene_full:~{gene_full_sparse_tar_gz}" "gene_spliced:~{gene_spliced_sparse_tar_gz}" \
                "gene_unspliced:~{gene_unspliced_sparse_tar_gz}" "gene_ambiguous:~{gene_ambiguous_sparse_tar_gz}"; do
      level="${spec%%:*}"
      tgz="${spec#*:}"
      [[ -n "${tgz}" ]] || continue
      mkdir "gb_${level}"
      tar -xzf "${tgz}" --no-same-owner -C "gb_${level}"
      d=$(ls -d gb_${level}/*/ | head -1)
      gene_body_dirs+=("${d%/}")
    done

    incorporate_gene_symbols_in_sc_features.py \
      --ref_gtf reference.gtf \
      --id_mappings id_mappings.tsv \
      --sparseM_dirs "${gene_dir}" "${isoform_dir}" "${splice_dir}" ${gene_body_dirs[@]+"${gene_body_dirs[@]}"} \
      ~{if defined(final_gtf) then "--LRAA_gtf final.gtf" else ""} \
      ~{if defined(gffcompare_tracking) then "--gffcompare_tracking " + gffcompare_tracking else ""}

    mv id_mappings.tsv.wAnnotIDs "~{updated_mapping_out}"
    
    # Only move updated GTF if final_gtf was provided
    if ~{defined(final_gtf)}; then
      mv final.gtf.updated.gtf "~{updated_gtf_out}"
    fi

    tar -zcf "~{gene_sparse_tar_out}" "${gene_dir}"
    tar -zcf "~{isoform_sparse_tar_out}" "${isoform_dir}"
    tar -zcf "~{splice_sparse_tar_out}" "${splice_dir}"
    for d in ${gene_body_dirs[@]+"${gene_body_dirs[@]}"}; do
      level="${d%%/*}"
      level="${level#gb_}"
      tar -zcf "~{sample_id}.withGeneSymbols.${level}-sparseM.tar.gz" -C "$(dirname "$d")" "$(basename "$d")"
    done

  >>>

  output {
    File? updated_gtf = "~{updated_gtf_out}"
    File annotated_id_mappings = "~{updated_mapping_out}"
    File annotated_gene_sparse_tar_gz = "~{gene_sparse_tar_out}"
    File annotated_isoform_sparse_tar_gz = "~{isoform_sparse_tar_out}"
    File annotated_splice_pattern_sparse_tar_gz = "~{splice_sparse_tar_out}"
    File? annotated_gene_full_sparse_tar_gz = "~{sample_id}.withGeneSymbols.gene_full-sparseM.tar.gz"
    File? annotated_gene_spliced_sparse_tar_gz = "~{sample_id}.withGeneSymbols.gene_spliced-sparseM.tar.gz"
    File? annotated_gene_unspliced_sparse_tar_gz = "~{sample_id}.withGeneSymbols.gene_unspliced-sparseM.tar.gz"
    File? annotated_gene_ambiguous_sparse_tar_gz = "~{sample_id}.withGeneSymbols.gene_ambiguous-sparseM.tar.gz"
  }

  runtime {

      predefinedMachineType: machine_type

      preemptible: preemptible_tries
    docker: docker
    cpu: 2
    memory: "~{memoryGB} GiB"
    disks: "local-disk ~{disksize} SSD"
  }
}


task split_pooled_quant_by_cluster {
    # Per-cluster quant.expr files from the ONE pooled final quantification: every read
    # row of the tracking is credited to the cluster of its cell barcode and summed.
    # No EM; util/sc/tracking_to_cluster_pseudobulk_exprs.py documents each column.
    # Reads of barcodes in no cluster are counted in no file, and reported in
    # read_partition_summary.
    input {
        Int preemptible_tries = 3
        String sample_id
        File quant_tracking
        File quant_expr
        File cell_clusters_info
        # Isoforms whose tracking rows are skipped: LRAA.wdl passes the alignment-mismapping
        # filter's log, since the filter removes isoforms from the gtf and quant.expr after
        # quantification and the tracking still holds their rows.
        File? exclude_transcripts
        String docker
        # One pass over the tracking, holding per (cluster, isoform) totals and the
        # barcodes seen; memory scales with isoforms x clusters plus barcodes, not with
        # the tracking's rows. MEASURED on the PBMC v0.50.0 ref-guided pooled tracking
        # (2.8 GB gz, 131 M rows, 14 clusters): 10.9 min wall, 1.3 GB peak RSS.
        Int memoryGB = 8
    }

    Int disksize = 20 + ceil(3 * size(quant_tracking, "GB"))
    # Machine shape (v0.47.1, generated text, identical in every N2D task). cpu: and memory:
    # stay as they are, so miniwdl's reservations do not change; this only names the Terra VM
    # (miniwdl ignores predefinedMachineType). N2D rather than C3D because the task uses at most
    # 2 cores, and C3D has no 2-core shape, or stays on an HDD disk, and Compute Engine docs
    # appear not to offer pd-standard on C3D (unprobed).
    Int shape_cpu = 2
    Int shape_memGB = memoryGB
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

        # The helper is INLINED:
        # this task runs in a separately pinned image while the .wdl comes from the
        # checkout, so calling a newly added script by name breaks whenever the two are
        # out of step. The text between the markers is util/sc/tracking_to_cluster_pseudobulk_exprs.py
        # verbatim (its unit tests are the tested source); pylib/test_inlined_wdl_scripts.py
        # fails when they differ. Edit the util script, then paste it here unchanged.
        cat > tracking_to_cluster_pseudobulk_exprs.py <<'LRAA_INLINED_SCRIPT_EOF'
#!/usr/bin/env python3
"""Per-cluster pseudobulk quant.expr files from ONE pooled single-cell quantification.

Single-cell mode (LRAA.wdl, single_cell = true) quantifies every cell in one LRAA run
(the pooled, all-cells EM). This script splits that one assignment by cell cluster: each read row of the pooled tracking file is credited to the
cluster of its cell barcode, and the rows are summed per (cluster, isoform). No EM is run
here, so every cluster's ambiguous reads keep the fractions the pooled EM gave them.

Columns are computed exactly as LRAA's streaming quant.expr writer computes them
(pylib/StreamingQuant.py write_expr), restricted to the cluster's reads:

    uniq_reads                 read rows with is_unique == 1
    all_reads                  sum of frac_assigned
    isoform_fraction           all_reads / the gene's all_reads in the cluster
    unique_gene_read_fraction  uniq_reads / the gene's all_reads in the cluster
    TPM                        all_reads / the cluster's all_reads, x 1e6
    RPM_total_reads            see below
    uniq_FSM_reads             read rows with is_unique == 1 and is_FSM == 1
    has_FSM_read               1 if any read row has is_FSM == 1

The remaining columns (exons, introns, splice_hash_code and any others) are copied from
the pooled quant.expr, which also fixes the isoform list: every cluster file lists every
isoform of the pooled file, zeros included, sorted by transcript_id as LRAA writes them.

RPM_total_reads: LRAA divides by the mapped reads in the bam it quantified. A cluster's
own mapped-read total is not known here, so the denominator is the cluster's assigned
reads (its all_reads total), which makes this column equal TPM. A comment line in each
file says so.

Reads from barcodes that are in no cluster are counted in the pooled quantification (and
in the single-cell matrices built from it) but in no cluster file. Their totals are
reported in the --partition_summary table.

Before writing anything the script checks that the tracking reproduces the pooled
quant.expr: per isoform, the per-cluster sums plus the unclustered remainder must equal
the pooled uniq_reads, uniq_FSM_reads and has_FSM_read exactly; a mismatch means the two
files are not from the same run and stops the script. all_reads is compared to the pooled
file's one-decimal rounding and only warned about: LRAA's default streaming writer reports
the tracking's sum, while the EM report path (stream_reads off) reports EM's own counts.

--exclude_transcripts names isoforms whose tracking rows are skipped: the isoforms LRAA's
alignment-mismapping filter removed from the gtf and quant.expr after quantification
(its log, <prefix>.mismapping_filter.log, can be given as is: the first column of each
non-comment line is read, and its header line is skipped). Their reads are then counted
in no cluster, as they are in no row of the pooled quant.expr. A transcript that is
neither excluded nor in the quant.expr still stops the script.

Output files are named <output_prefix>.<cluster>.LRAA.quant-only.quant.expr, the names
the former per-cluster quant runs wrote, so readers that take the cluster from the file
name (util/sc/site_usage/build_site_event_read_tracks.py) keep working.
"""

import argparse
import collections
import gzip
import logging
import os
import shutil
import subprocess
import sys

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s : %(levelname)s : %(message)s",
    datefmt="%H:%M:%S",
)
logger = logging.getLogger(__name__)

UNCLUSTERED = "__unclustered__"
# all_reads is written with one decimal, so a correct sum can sit up to 0.05 away
ALL_READS_TOLERANCE = 0.051


def open_text(path):
    """Text handle on a plain or gzipped file; gzip goes through pigz when available."""
    if not path.endswith(".gz"):
        return open(path, "rt")
    if shutil.which("pigz"):
        proc = subprocess.Popen(["pigz", "-dc", path], stdout=subprocess.PIPE, text=True)
        return _ProcReader(proc, path)
    return gzip.open(path, "rt")


class _ProcReader:
    """File-like wrapper that checks the decompressor's exit status on close."""

    def __init__(self, proc, path):
        self.proc = proc
        self.path = path

    def __iter__(self):
        return iter(self.proc.stdout)

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.proc.stdout.close()
        rc = self.proc.wait()
        if rc != 0 and exc[0] is None:
            raise RuntimeError(f"pigz -dc {self.path} exited {rc}")
        return False


def read_cell_clusters(path):
    """cell_barcode -> cluster, parsed as util/sc/partition_bam_by_cell_cluster.py does:
    two tab-separated fields per line; the exact header row 'cell_barcode<TAB>cluster'
    on line 1 is skipped; other lines without two fields are skipped."""
    cell_to_cluster = dict()
    with open(path, "rt") as fh:
        for lineno, line in enumerate(fh, start=1):
            vals = line.rstrip().split("\t")
            if len(vals) != 2:
                continue
            barcode, cluster = vals
            if lineno == 1 and (barcode, cluster) == ("cell_barcode", "cluster"):
                continue
            cell_to_cluster[barcode] = cluster
    if not cell_to_cluster:
        raise SystemExit(f"no cell -> cluster assignments read from {path}")
    return cell_to_cluster


def read_pooled_expr(path):
    """(comment lines, header fields, rows as lists) of the pooled quant.expr."""
    comments, header, rows = [], None, []
    with open_text(path) as fh:
        for line in fh:
            if line.startswith("#"):
                comments.append(line.rstrip("\n"))
                continue
            vals = line.rstrip("\n").split("\t")
            if header is None:
                header = vals
                continue
            rows.append(vals)
    if header is None:
        raise SystemExit(f"no header line in {path}")
    for col in ("gene_id", "transcript_id", "uniq_reads", "all_reads", "isoform_fraction",
                "unique_gene_read_fraction", "TPM", "RPM_total_reads", "uniq_FSM_reads",
                "has_FSM_read"):
        if col not in header:
            raise SystemExit(f"{path}: column {col} missing")
    return comments, header, rows


class Totals:
    __slots__ = ("frac", "uniq", "uniq_fsm", "any_fsm")

    def __init__(self):
        self.frac = 0.0
        self.uniq = 0
        self.uniq_fsm = 0
        self.any_fsm = False


def read_excluded_transcripts(path):
    """Transcript ids from the first column; '#' lines and a transcript_id header skipped."""
    excluded = set()
    with open(path, "rt") as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            tid = line.rstrip("\n").split("\t", 1)[0]
            if tid != "transcript_id":
                excluded.add(tid)
    return excluded


def tally_tracking(path, cell_to_cluster, known_transcripts, excluded_transcripts=frozenset()):
    """(cluster, transcript_id) -> Totals over the tracking rows, plus per-group counts of
    read rows and distinct barcodes. Barcodes in no cluster go to UNCLUSTERED. Rows of
    excluded_transcripts are skipped."""
    totals = collections.defaultdict(Totals)
    barcodes_seen = collections.defaultdict(set)
    col = None
    n_rows = 0
    n_excluded = 0
    with open_text(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            vals = line.rstrip("\n").split("\t")
            if vals[0] == "gene_id":
                if col is None:
                    col = {name: i for i, name in enumerate(vals)}
                    for name in ("transcript_id", "read_name", "frac_assigned", "is_unique", "is_FSM"):
                        if name not in col:
                            raise SystemExit(f"{path}: tracking column {name} missing")
                    i_tx, i_read = col["transcript_id"], col["read_name"]
                    i_frac, i_uniq, i_fsm = col["frac_assigned"], col["is_unique"], col["is_FSM"]
                continue
            if col is None:
                raise SystemExit(f"{path}: data row before the column header")
            n_rows += 1
            transcript_id = vals[i_tx]
            if transcript_id in excluded_transcripts:
                n_excluded += 1
                continue
            if transcript_id not in known_transcripts:
                raise SystemExit(
                    f"{path}: transcript {transcript_id} is not in the pooled quant.expr; "
                    "the tracking and quant.expr must come from the same quantification")
            barcode = vals[i_read].split("^", 1)[0]
            cluster = cell_to_cluster.get(barcode, UNCLUSTERED)
            barcodes_seen[cluster].add(barcode)
            t = totals[(cluster, transcript_id)]
            t.frac += float(vals[i_frac])
            if vals[i_fsm] == "1":
                t.any_fsm = True
            if vals[i_uniq] == "1":
                t.uniq += 1
                if vals[i_fsm] == "1":
                    t.uniq_fsm += 1
    if col is None:
        raise SystemExit(f"{path}: no tracking column header found")
    logger.info("read %d tracking rows", n_rows)
    if excluded_transcripts:
        logger.info("skipped %d rows of %d excluded transcripts", n_excluded, len(excluded_transcripts))
    return totals, barcodes_seen


def check_against_pooled(header, rows, totals):
    """Per isoform, clusters + unclustered must reproduce the pooled quant.expr."""
    ix = {name: i for i, name in enumerate(header)}
    by_tx = collections.defaultdict(Totals)
    for (cluster, tx), t in totals.items():
        s = by_tx[tx]
        s.frac += t.frac
        s.uniq += t.uniq
        s.uniq_fsm += t.uniq_fsm
        s.any_fsm = s.any_fsm or t.any_fsm
    bad, off = [], []
    for r in rows:
        tx = r[ix["transcript_id"]]
        s = by_tx.get(tx, Totals())
        if (int(r[ix["uniq_reads"]]) != s.uniq
                or int(r[ix["uniq_FSM_reads"]]) != s.uniq_fsm
                or (r[ix["has_FSM_read"]] == "1") != s.any_fsm):
            bad.append((tx, r[ix["uniq_reads"]], s.uniq, r[ix["uniq_FSM_reads"]], s.uniq_fsm,
                        r[ix["has_FSM_read"]], int(s.any_fsm)))
        pooled_all = float(r[ix["all_reads"]])
        if abs(pooled_all - s.frac) > ALL_READS_TOLERANCE + 1e-4 * pooled_all:
            off.append((tx, r[ix["all_reads"]], f"{s.frac:.3f}"))
    if off:
        # The streaming writer (LRAA's default, stream_reads) reports all_reads as the sum
        # of the tracking's frac_assigned, so this should not happen there. The EM report
        # path (stream_reads off) reports EM's own counts, which can differ slightly.
        for o in off[:10]:
            logger.warning("all_reads differs, pooled quant.expr vs tracking sum: %s %s / %s", *o)
        logger.warning("%d of %d isoforms: pooled all_reads differs from the tracking's sum of "
                       "frac_assigned; cluster values are tracking sums", len(off), len(rows))
    if bad:
        for b in bad[:10]:
            logger.error("pooled vs tracking mismatch: %s uniq %s/%s uniqFSM %s/%s hasFSM %s/%s", *b)
        raise SystemExit(
            f"{len(bad)} isoforms: the tracking does not reproduce the pooled quant.expr's "
            "uniq_reads, uniq_FSM_reads or has_FSM_read; the two files must come from the "
            "same quantification")


def write_cluster_expr(path, comments, header, rows, cluster, totals):
    ix = {name: i for i, name in enumerate(header)}
    gene_of = {r[ix["transcript_id"]]: r[ix["gene_id"]] for r in rows}
    gene_frac = collections.defaultdict(float)
    cluster_total = 0.0
    for r in rows:
        t = totals.get((cluster, r[ix["transcript_id"]]))
        if t is not None:
            gene_frac[gene_of[r[ix["transcript_id"]]]] += t.frac
            cluster_total += t.frac
    zero = Totals()
    with open(path, "wt") as ofh:
        for c in comments:
            print(c, file=ofh)
        print(f"# cluster {cluster}: derived from the pooled (all cells) quantification by "
              "summing the cluster's cells; RPM_total_reads is per million of the cluster's "
              "assigned reads (equal to TPM)", file=ofh)
        print("\t".join(header), file=ofh)
        for r in sorted(rows, key=lambda r: r[ix["transcript_id"]]):
            tx = r[ix["transcript_id"]]
            t = totals.get((cluster, tx), zero)
            gene_total = gene_frac.get(gene_of[tx], 0.0)
            out = list(r)
            out[ix["uniq_reads"]] = f"{t.uniq}"
            out[ix["all_reads"]] = f"{t.frac:.1f}"
            out[ix["isoform_fraction"]] = f"{(t.frac / gene_total if gene_total > 0 else 0.0):.3f}"
            out[ix["unique_gene_read_fraction"]] = f"{(t.uniq / gene_total if gene_total > 0 else 0.0):.3f}"
            tpm = t.frac / cluster_total * 1e6 if cluster_total > 0 else 0.0
            out[ix["TPM"]] = f"{tpm:.3f}"
            out[ix["RPM_total_reads"]] = f"{tpm:.3f}"
            out[ix["uniq_FSM_reads"]] = f"{t.uniq_fsm}"
            out[ix["has_FSM_read"]] = "1" if t.any_fsm else "0"
            print("\t".join(out), file=ofh)
    return cluster_total


def main():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--tracking", required=True,
                        help="pooled LRAA quant.tracking (.gz ok)")
    parser.add_argument("--quant_expr", required=True,
                        help="pooled LRAA quant.expr from the same quantification")
    parser.add_argument("--cell_clusters", required=True,
                        help="cell_barcode <tab> cluster (as given to partition_bam_by_cell_cluster.py)")
    parser.add_argument("--output_prefix", required=True,
                        help="files are written as <output_prefix>.<cluster>.LRAA.quant-only.quant.expr")
    parser.add_argument("--output_dir", default=".", help="directory for the per-cluster files")
    parser.add_argument("--partition_summary", default=None,
                        help="optional TSV: per cluster (and unclustered) barcodes with reads, "
                             "read rows' assigned reads, unique reads")
    parser.add_argument("--exclude_transcripts", default=None,
                        help="optional file of transcript ids (first column) whose tracking rows "
                             "are skipped, e.g. LRAA's mismapping_filter.log")
    args = parser.parse_args()

    cell_to_cluster = read_cell_clusters(args.cell_clusters)
    clusters = sorted(set(cell_to_cluster.values()))
    if UNCLUSTERED in clusters:
        raise SystemExit(f"a cluster is named {UNCLUSTERED}, which this script reserves")
    logger.info("%d barcodes in %d clusters", len(cell_to_cluster), len(clusters))

    comments, header, rows = read_pooled_expr(args.quant_expr)
    known = {r[header.index("transcript_id")] for r in rows}
    logger.info("%d isoforms in the pooled quant.expr", len(rows))

    excluded = set()
    if args.exclude_transcripts:
        excluded = read_excluded_transcripts(args.exclude_transcripts)
        both = sorted(excluded & known)
        if both:
            raise SystemExit(
                f"{len(both)} excluded transcript(s) are in the pooled quant.expr, e.g. {both[0]}; "
                "the exclusion list and quant.expr must describe the same model set")

    totals, barcodes_seen = tally_tracking(args.tracking, cell_to_cluster, known, excluded)
    check_against_pooled(header, rows, totals)

    os.makedirs(args.output_dir, exist_ok=True)
    assigned = dict()
    for cluster in clusters:
        path = os.path.join(args.output_dir, f"{args.output_prefix}.{cluster}.LRAA.quant-only.quant.expr")
        assigned[cluster] = write_cluster_expr(path, comments, header, rows, cluster, totals)
        logger.info("cluster %s: %.1f assigned reads -> %s", cluster, assigned[cluster], path)

    group_frac = collections.defaultdict(float)
    group_uniq = collections.defaultdict(int)
    for (c, _), t in totals.items():
        group_frac[c] += t.frac
        group_uniq[c] += t.uniq
    unclustered = group_frac[UNCLUSTERED]
    pooled = sum(group_frac.values())
    logger.info("unclustered barcodes: %d, %.1f assigned reads (%.2f%% of %.1f)",
                len(barcodes_seen.get(UNCLUSTERED, ())), unclustered,
                100.0 * unclustered / pooled if pooled else 0.0, pooled)

    if args.partition_summary:
        with open(args.partition_summary, "wt") as ofh:
            print("# Reads of the pooled quantification by cell cluster. assigned_reads: sum of "
                  "frac_assigned; unique_reads: read rows assigned to one isoform only. The "
                  "__unclustered__ row holds barcodes in no cluster: counted in the single-cell "
                  "matrices, in no cluster's pseudobulk.", file=ofh)
            print("\t".join(["cluster", "barcodes_with_reads", "assigned_reads", "unique_reads",
                             "fraction_of_assigned_reads"]), file=ofh)
            for cluster in clusters + [UNCLUSTERED]:
                a, u = group_frac[cluster], group_uniq[cluster]
                print("\t".join([cluster, str(len(barcodes_seen.get(cluster, ()))), f"{a:.1f}", str(u),
                                 f"{(a / pooled if pooled else 0.0):.6f}"]), file=ofh)

    return 0


if __name__ == "__main__":
    sys.exit(main())
LRAA_INLINED_SCRIPT_EOF

        python3 tracking_to_cluster_pseudobulk_exprs.py \
            --tracking ~{quant_tracking} \
            --quant_expr ~{quant_expr} \
            --cell_clusters ~{cell_clusters_info} \
            --output_prefix ~{sample_id} \
            --output_dir cluster_exprs \
            --partition_summary ~{sample_id}.LRAA.final.cluster_read_partition.tsv \
            ~{if defined(exclude_transcripts) then "--exclude_transcripts '" + exclude_transcripts + "'" else ""}
    >>>

    output {
        Array[File] cluster_quant_exprs = glob("cluster_exprs/*.quant.expr")
        File read_partition_summary = "~{sample_id}.LRAA.final.cluster_read_partition.tsv"
    }

    runtime {

        predefinedMachineType: machine_type

        preemptible: preemptible_tries
        docker: docker
        # 1 core for the parse, 1 for pigz decompressing the tracking
        cpu: 2
        memory: "~{memoryGB} GiB"
        disks: "local-disk ~{disksize} SSD"
    }
}


task build_cluster_pseudobulk_matrices {
    input {
        Int preemptible_tries = 3
        String sample_id
        Array[File] quant_expr_files
        String docker
        Int memoryGB = 8
    }

    Int disksize = 20 + ceil(10 * length(quant_expr_files))

    String output_prefix = "~{sample_id}.LRAA.cluster_pseudobulk"
    # Machine shape (v0.47.1, generated text, identical in every N2D task). cpu: and memory:
    # stay as they are, so miniwdl's reservations do not change; this only names the Terra VM
    # (miniwdl ignores predefinedMachineType). N2D rather than C3D because the task uses at most
    # 2 cores, and C3D has no 2-core shape, or stays on an HDD disk, and Compute Engine docs
    # appear not to offer pd-standard on C3D (unprobed).
    Int shape_cpu = 1
    Int shape_memGB = memoryGB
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
        set -ex

        build_LRAA_expr_matrices.py \
            --output_prefix ~{output_prefix} \
            --quant_files ~{sep=' ' quant_expr_files}
    >>>

    output {
        File cluster_gene_counts_matrix = "~{output_prefix}.gene.counts.matrix"
        File cluster_gene_TPM_matrix = "~{output_prefix}.gene.TPM.matrix"
        File cluster_isoform_counts_matrix = "~{output_prefix}.isoform.counts.matrix"
        File cluster_isoform_TPM_matrix = "~{output_prefix}.isoform.TPM.matrix"
        File cluster_isoform_counts_forDiffIsoUsage = "~{output_prefix}.isoform.counts.matrix.forDiffIsoUsage"
    }

    runtime {

        predefinedMachineType: machine_type

        preemptible: preemptible_tries
        docker: docker
        cpu: 1
        memory: "~{memoryGB} GiB"
        disks: "local-disk ~{disksize} SSD"
    }
}


task LRAA_tar_outputs {
    input {
        Int preemptible_tries = 3
        String tar_directory_name
        Array[File] input_files
        String docker
    }

    Int memoryGB = 8
    Int disksize = 20 + ceil(5 * size(input_files, "GiB"))
    # Machine shape (v0.47.1, generated text, identical in every N2D task). cpu: and memory:
    # stay as they are, so miniwdl's reservations do not change; this only names the Terra VM
    # (miniwdl ignores predefinedMachineType). N2D rather than C3D because the task uses at most
    # 2 cores, and C3D has no 2-core shape, or stays on an HDD disk, and Compute Engine docs
    # appear not to offer pd-standard on C3D (unprobed).
    Int shape_cpu = 1
    Int shape_memGB = memoryGB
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

        set -ex

        mkdir ~{tar_directory_name}

        for file in "~{sep=' ' input_files}"; do
           cp $file ~{tar_directory_name}/
        done
        
        tar -zcvf ~{tar_directory_name}.tar.gz ~{tar_directory_name}/

    >>>


    output {
        File tar_gz = "~{tar_directory_name}.tar.gz"
    }

    runtime {

        predefinedMachineType: machine_type

        preemptible: preemptible_tries
        docker: docker
        cpu: 1
        memory: "~{memoryGB} GiB"
        disks: "local-disk ~{disksize} SSD"
    }
}


task collate_read_assignment_summaries {
    # Cross-invocation collation of LRAA's per-invocation read_assignment summaries.
    # Called once per PHASE, never across phases: an init/pseudobulk pass and a
    # per-cluster pass count the same underlying reads under different normalization,
    # so their totals legitimately disagree and one table holding both would invite a
    # false reconciliation.
    input {
        Int preemptible_tries = 3
        # One merged read_assignment.summary.tsv per LRAA invocation, chunked or not.
        Array[File] summaryFiles
        # Paired BY POSITION with summaryFiles; the util exits 2 naming both counts if
        # the lengths differ, so a caller cannot silently mislabel rows.
        Array[String] clusterIds
        String outputFilePrefix
        # WHICH read population these counts are over, written as the table's last
        # column. Deliberately REQUIRED here rather than defaulted: the util defaults
        # it to "unspecified" so an unwired caller is honest, and a WDL call site that
        # forgot it should fail the check instead. The label exists because an
        # all_clusters reads_total is a sum over per-cluster populations, each thinned
        # independently by coverage normalization, and is NOT comparable to a
        # pooled-normalized figure -- measured ~95,064 pooled against 198,415 summed
        # over 32 clusters, ~2x apart and both correct. Naming the population makes
        # that non-comparability machine-visible so nobody diffs the two files.
        String population
        # The aggregate row across every input. Turn it OFF for a single-invocation
        # phase, where it would merely restate that one invocation's row.
        Boolean emitAllClusters = true
        String docker
    }

    # Text collation over a few hundred small TSVs; the inputs are the only thing on
    # disk that scales, and the output is smaller than their sum.
    Int diskGB = ceil(size(summaryFiles, "GB") * 3.0) + 10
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

    # On PATH in the image via util/misc, so invoked bare.
    collate_read_assignment_summaries.py \
        ~{sep=" " prefix("--summary ", summaryFiles)} \
        ~{sep=" " prefix("--cluster_id ", clusterIds)} \
        --population ~{population} \
        ~{true="" false="--no_all_clusters" emitAllClusters} \
        --output "~{outputFilePrefix}.read_assignment.summary.collated.tsv"
    >>>

    output {
        File collatedSummary = "~{outputFilePrefix}.read_assignment.summary.collated.tsv"
    }

    runtime {

        predefinedMachineType: machine_type

        preemptible: preemptible_tries
        docker: docker
        cpu: 1
        memory: "2 GiB"
        disks: "local-disk ~{diskGB} SSD"
    }
}


task build_rdna_mask_bed {
    # The rDNA mask an LRAA run builds for this genome (pylib/RdnaMask.py, default settings and
    # bundled cassette), as a bed of the regions whose alignments LRAA discards.
    input {
        File genome
        # LRAA config genome_build: the rDNA unit bundled for it; none masks no rDNA.
        String genome_build = "human-GRCh38"
        String docker
        Int cpu = 4
        Int memoryGB = 24
    }
    Int disk_size = ceil(size(genome, "GiB") * 3) + 20
    # Machine shape (v0.47.1, generated text, identical in every N2D task). cpu: and memory:
    # stay as they are, so miniwdl's reservations do not change; this only names the Terra VM
    # (miniwdl ignores predefinedMachineType). N2D rather than C3D because the task uses at most
    # 2 cores, and C3D has no 2-core shape, or stays on an HDD disk, and Compute Engine docs
    # appear not to offer pd-standard on C3D (unprobed).
    Int shape_cpu = cpu
    Int shape_memGB = memoryGB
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
        # An image older than LRAA v0.54.0 has no build_rdna_mask_bed.py: emit no mask rather than
        # fail the workflow.
        if ! command -v build_rdna_mask_bed.py > /dev/null; then
            echo "build_rdna_mask_bed.py not in this image (LRAA < v0.54.0): no rdna_mask_bed output" >&2
            exit 0
        fi
        build_rdna_mask_bed.py --genome ~{genome} --output rdna_mask.bed --CPU ~{cpu} --genome_build ~{genome_build}
    >>>
    output {
        File? rdna_mask_bed = "rdna_mask.bed"
    }
    runtime {
        predefinedMachineType: machine_type
        docker: docker
        cpu: cpu
        memory: "~{memoryGB} GiB"
        disks: "local-disk ~{disk_size} SSD"
        preemptible: 3
    }
}
