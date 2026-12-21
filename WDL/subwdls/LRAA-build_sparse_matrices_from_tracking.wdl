version 1.0

workflow BuildSparseMatricesFromTracking {
  input {
    String sample_id
    File tracking_file
    String docker = "us-central1-docker.pkg.dev/methods-dev-lab/lraa/lraa-sc:latest"
    Int memoryGB = 16
    String csv_engine = "direct"
    Int gzip_level = 1
    Boolean emit_dense_counts = false
  }

  call sc_build_sparse_matrices_from_tracking as build_sc_sparse_matrices {
    input:
      sample_id = sample_id,
      tracking_file = tracking_file,
      docker = docker,
      memoryGB = memoryGB,
      csv_engine = csv_engine,
      gzip_level = gzip_level,
      emit_dense_counts = emit_dense_counts
  }

  output {
    File mapping_file = build_sc_sparse_matrices.mapping_file
    # Optional: only produced under emit_dense_counts. They are 111 GiB on a
    # 1.5 B-read library, and no workflow output block references them -- they
    # were delocalized and then dropped. See PLAN.sc_sparse_from_shards.md.
    File? gene_counts = build_sc_sparse_matrices.gene_counts
    File? isoform_counts = build_sc_sparse_matrices.isoform_counts
    File? splice_pattern_counts = build_sc_sparse_matrices.splice_pattern_counts

    File gene_sparse_dir_tgz = build_sc_sparse_matrices.gene_sparse_dir_tgz
    File isoform_sparse_dir_tgz = build_sc_sparse_matrices.isoform_sparse_dir_tgz
    File splice_pattern_sparse_dir_tgz = build_sc_sparse_matrices.splice_pattern_sparse_dir_tgz
  }
}


task sc_build_sparse_matrices_from_tracking {
  input {
    Int preemptible_tries = 3
    String sample_id
    File tracking_file
    String docker
    # PROVISIONAL, not measured on this code path. The old build peaked at
    # 114.6 GiB on a 1.5 B-read library, so the previous default of 32 was 3.6x
    # low and a guaranteed OOM on any cgroup-backed backend. 64 is an estimate:
    # a faithful replica of this code measured 54.61 GiB, and removing the
    # explicit sum_duplicates() should take roughly 23 GiB off that -- but the
    # edited script itself has not been run at full scale. Re-derive from a real
    # run before treating this as a sizing rule; a size(tracking_file)-based
    # formula is likely the right end state.
    Int memoryGB = 64
    String csv_engine = "direct"
    Int gzip_level = 1
    Boolean emit_dense_counts = false
  }

  # 148 GB for a 49 GB tracking file. That was under-budgeted while the dense
  # *_cell_counts.tsv files were written (111 GiB of them); with those off the
  # peak occupancy is the localized input plus the uncompressed .mtx files.
  Int disksize = 50 + ceil(2 * size(tracking_file, "GB"))

  String output_prefix = "~{sample_id}.LRAA.sc"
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
    set -ex

    singlecell_tracking_to_sparse_matrix.py \
      --tracking ~{tracking_file} \
      --output_prefix ~{output_prefix} \
      --csv_engine ~{csv_engine} \
      --gzip_level ~{gzip_level} \
      ~{true="--emit_dense_counts" false="" emit_dense_counts}

    # Tar the generated sparse matrix directories for compact output
    # NOTE: the archive filenames below intentionally use "." rather than the "^"
    # that singlecell_tracking_to_sparse_matrix.py uses for the source directory
    # names: these tar.gz files are passed as File inputs to downstream tasks, and
    # Apptainer's --bind spec parser mis-splits paths containing a literal "^"
    # (Docker's bind mounts are unaffected, but the WDL must work under both).
    if command -v pigz >/dev/null 2>&1; then
      tar --use-compress-program="pigz -~{gzip_level}" -cvf "~{output_prefix}.gene-sparseM.tar.gz" "~{output_prefix}^gene-sparseM" || true
      tar --use-compress-program="pigz -~{gzip_level}" -cvf "~{output_prefix}.isoform-sparseM.tar.gz" "~{output_prefix}^isoform-sparseM" || true
      tar --use-compress-program="pigz -~{gzip_level}" -cvf "~{output_prefix}.splice_pattern-sparseM.tar.gz" "~{output_prefix}^splice_pattern-sparseM" || true
    else
      tar -zcvf "~{output_prefix}.gene-sparseM.tar.gz" "~{output_prefix}^gene-sparseM" || true
      tar -zcvf "~{output_prefix}.isoform-sparseM.tar.gz" "~{output_prefix}^isoform-sparseM" || true
      tar -zcvf "~{output_prefix}.splice_pattern-sparseM.tar.gz" "~{output_prefix}^splice_pattern-sparseM" || true
    fi
  >>>

  output {
    File mapping_file = "~{output_prefix}.gene_transcript_splicehashcode.tsv"
    File? gene_counts = "~{output_prefix}.gene_cell_counts.tsv"
    File? isoform_counts = "~{output_prefix}.isoform_cell_counts.tsv"
    File? splice_pattern_counts = "~{output_prefix}.splice_pattern_cell_counts.tsv"

    File gene_sparse_dir_tgz = "~{output_prefix}.gene-sparseM.tar.gz"
    File isoform_sparse_dir_tgz = "~{output_prefix}.isoform-sparseM.tar.gz"
    File splice_pattern_sparse_dir_tgz = "~{output_prefix}.splice_pattern-sparseM.tar.gz"
  }

  runtime {

      predefinedMachineType: machine_type

      preemptible: preemptible_tries
    docker: docker
    # The script is single-threaded; only pigz uses more, and only for the
    # output compression at the end.
    cpu: 2
    memory: "~{memoryGB} GiB"
    disks: "local-disk ~{disksize} SSD"
  }
}


# ---------------------------------------------------------------------------
# Per-shard build + streaming merge.
#
# The task above builds the whole library's matrices in one single-threaded
# pass over the merged tracking file: 12.48 h and 114.6 GiB on a 1.5 B-read
# library. These two split that work by shard.
#
# A shard is a (cluster, contig) partition. Every (feature, cell) pair belongs
# to exactly one shard, because feature -> contig and cell -> cluster are both
# functions, so the merge never sums across shards. See
# PLAN.sc_sparse_from_shards.md.
#
# sc_build_shard_sparse runs on the sc image rather than inside
# LRAA_runner_task, because lraa-core carries numpy but not pandas or scipy.
# Called from inside LRAA.wdl's per-contig scatter, so each shard's build starts
# as soon as that shard's runner finishes and overlaps the other shards' work --
# there is no barrier. The alternative, adding pandas and scipy to lraa-base so
# the build can happen in the runner task itself, would avoid re-localizing the
# shard tracking file; it was not taken because it puts those dependencies into
# every published image.
# ---------------------------------------------------------------------------

task sc_build_shard_sparse {
  input {
    Int preemptible_tries = 3
    String shard_name
    File tracking_file
    # The alignment-mismapping filter's log. Given, the isoforms it names are removed
    # from this shard's tracking first and their reads re-split over the surviving
    # isoforms (util/apply_mismapping_filter_to_tracking.py), exactly as the filter
    # corrects the merged tracking, so the matrices agree with the filtered gtf.
    File? mismapping_filter_log
    String docker
    # Scales with this shard's non-zeros, not the library's. Measured over all 25
    # VILLAGE shards: chr1 (163.6 M rows, 75.2 M isoform non-zeros) peaked at
    # 3.29 GiB and every other shard below that, so 8 GiB carries ~2.4x headroom.
    # Non-zeros drive it, not rows -- chrM has 83.5 M rows but oversimplified
    # collapses to 3.1 M non-zeros and 0.61 GiB.
    Int memoryGB = 8
    Int cpu = 1
  }

  Int disksize = 20 + ceil(5 * size(tracking_file, "GB"))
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
    set -ex
    mkdir -p shard_out
    tracking="~{tracking_file}"
    if [ -n "~{default="" mismapping_filter_log}" ]; then
      # same compression as the input, and tracking_to_shard_sparse.py picks its
      # reader from the name, so the name follows the input's
      corrected=shard.mismap_filtered.quant.tracking
      case "$tracking" in *.gz) corrected="${corrected}.gz" ;; esac
      apply_mismapping_filter_to_tracking.py \
        --filter_log "~{default="" mismapping_filter_log}" \
        --tracking "$tracking" \
        --output "$corrected" \
        --label "~{shard_name}"
      tracking="$corrected"
    fi
    tracking_to_shard_sparse.py \
      --tracking "$tracking" \
      --outdir shard_out \
      --shard "~{shard_name}"
    tar -cf "~{shard_name}.sc_shard_sparse.tar" -C shard_out .
  >>>

  output {
    File shard_sparse_tar = "~{shard_name}.sc_shard_sparse.tar"
  }

  runtime {

      predefinedMachineType: machine_type

      preemptible: preemptible_tries
    docker: docker
    cpu: cpu
    memory: "~{memoryGB} GiB"
    disks: "local-disk ~{disksize} SSD"
  }
}


task merge_sc_shard_sparse {
  input {
    Int preemptible_tries = 3
    String sample_id
    Array[File] shard_sparse_tars
    String docker
    # The merge holds no matrix -- file handles, the barcode remaps and one
    # output row. Measured at library scale on VILLAGE's 25 shards (2.97 M
    # barcodes, 1.87 B non-zeros over the three levels): 7.22 GiB peak including
    # the gzip of every output, so 16 GiB carries ~2.2x headroom.
    Int memoryGB = 16
    Int gzip_level = 1
    # Set for cluster-guided runs, where one feature legitimately comes from
    # several shards (the clusters) carrying disjoint cells. Left false in basic
    # mode so that a feature appearing twice is reported as the error it is.
    Boolean shared_features = false
  }

  Int disksize = 100 + ceil(8 * size(shard_sparse_tars, "GB"))

  String output_prefix = "~{sample_id}.LRAA.sc"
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

    mkdir -p shards
    i=0
    for t in ~{sep=' ' shard_sparse_tars}; do
      i=$((i+1))
      d="shards/$(printf 's%04d' $i)"
      mkdir -p "$d"
      tar -xf "$t" -C "$d"
    done

    merge_shard_sparse_matrices.py \
      --shard_dirs shards/s* \
      --output_prefix "~{output_prefix}" \
      --gzip_level ~{gzip_level} \
      ~{true="--shared-features" false="" shared_features}

    # Same naming as sc_build_sparse_matrices_from_tracking: the archives use
    # "." where the directories use "^", because Apptainer's --bind spec parser
    # mis-splits paths containing a literal "^".
    for level in gene isoform splice_pattern; do
      if command -v pigz >/dev/null 2>&1; then
        tar --use-compress-program="pigz -~{gzip_level}" \
            -cvf "~{output_prefix}.${level}-sparseM.tar.gz" "~{output_prefix}^${level}-sparseM"
      else
        tar -zcvf "~{output_prefix}.${level}-sparseM.tar.gz" "~{output_prefix}^${level}-sparseM"
      fi
    done
  >>>

  output {
    File mapping_file = "~{output_prefix}.gene_transcript_splicehashcode.tsv"
    File gene_sparse_dir_tgz = "~{output_prefix}.gene-sparseM.tar.gz"
    File isoform_sparse_dir_tgz = "~{output_prefix}.isoform-sparseM.tar.gz"
    File splice_pattern_sparse_dir_tgz = "~{output_prefix}.splice_pattern-sparseM.tar.gz"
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


# ---------------------------------------------------------------------------
# Single-nucleus mode: the gene-body matrices, from LRAA's gene-body sidecar
# (<prefix>.quant.gene_body.tracking.gz, config gene_body_counts).
#
# One task over the run's merged sidecar, whichever way the standard matrices were
# built (per-shard and merged, or library-wide): the sidecar is merged by LRAA.wdl in
# every scattering mode, so this has one input shape. Writes gene_full (S + U + A,
# intronic reads included) and the three splice-class matrices, which share one
# feature and one barcode list, and the per-barcode table of their totals
# (util/sc/gene_body_cell_stats.py).
#
# Memory follows the nonzeros, not the reads: the builder folds integer triples into
# sparse matrices as it streams (docs/single_nucleus_intronic_gene_counts.md).
# ---------------------------------------------------------------------------

task sc_build_gene_body_sparse {
  input {
    Int preemptible_tries = 3
    String sample_id
    File gene_body_tracking
    String docker
    Int memoryGB = 32
    Int gzip_level = 1
  }

  Int disksize = 50 + ceil(3 * size(gene_body_tracking, "GB"))
  String output_prefix = "~{sample_id}.LRAA.sc"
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

    # The run's strandedness check (from the sidecar's per-unit strand-check lines) is
    # written to a table, since a task's log warning is easy to lose.
    gene_body_tracking_to_sparse_matrix.py \
      --gene_body_tracking ~{gene_body_tracking} \
      --output_prefix ~{output_prefix} \
      --gzip_level ~{gzip_level} \
      --strand_check_tsv "~{output_prefix}.gene_body_strand_check.tsv"

    gene_body_cell_stats.py \
      --sparseM_prefix ~{output_prefix} \
      --output "~{output_prefix}.gene_body_cell_stats.tsv.gz"

    # "." rather than "^" in the archive names; see sc_build_sparse_matrices_from_tracking.
    for level in gene_full gene_spliced gene_unspliced gene_ambiguous; do
      if command -v pigz >/dev/null 2>&1; then
        tar --use-compress-program="pigz -~{gzip_level}" \
            -cvf "~{output_prefix}.${level}-sparseM.tar.gz" "~{output_prefix}^${level}-sparseM"
      else
        tar -zcvf "~{output_prefix}.${level}-sparseM.tar.gz" "~{output_prefix}^${level}-sparseM"
      fi
    done
  >>>

  output {
    File gene_full_sparse_dir_tgz = "~{output_prefix}.gene_full-sparseM.tar.gz"
    File gene_spliced_sparse_dir_tgz = "~{output_prefix}.gene_spliced-sparseM.tar.gz"
    File gene_unspliced_sparse_dir_tgz = "~{output_prefix}.gene_unspliced-sparseM.tar.gz"
    File gene_ambiguous_sparse_dir_tgz = "~{output_prefix}.gene_ambiguous-sparseM.tar.gz"
    File cell_stats_tsv = "~{output_prefix}.gene_body_cell_stats.tsv.gz"
    File strand_check_tsv = "~{output_prefix}.gene_body_strand_check.tsv"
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
