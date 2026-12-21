version 1.0

workflow LRAA_merge_gtfs_from_sample_set {

    input {
        String sample_set_id
        Array[File] sample_gtfs
        File referenceGenome

        # Default: respect TSS/PolyA annotations on the input gtfs. Set true for the
        # former non-HiFi merge that ignores them.
        Boolean ignore_TSS_POLYA = false
        # LRAA_Globals.config overrides (JSON object) for merge_LRAA_GTFs.py --config_update.
        # Unset by default. '{"allow_unflagged_LRAA_guide": true}' merges sample GTFs
        # written before v0.50.0, which lack ref_splice_pattern / ref_supported.
        String? config_update_json
        Int memoryGB = 64
        Int cpu = 8
        String docker = "us-central1-docker.pkg.dev/methods-dev-lab/lraa/lraa-core:latest"
    }

    call lraa_merge_gtf_task {
        input:
            sample_id = sample_set_id,
            input_gtfs = sample_gtfs,
            referenceGenome = referenceGenome,
            ignore_TSS_POLYA = ignore_TSS_POLYA,
            config_update_json = config_update_json,
            docker = docker,
            memoryGB = memoryGB,
            cpu = cpu
    }

    output {
        File mergedGTF = lraa_merge_gtf_task.mergedGTF
        File? mergedTracking = lraa_merge_gtf_task.mergedTracking
    }
}


task lraa_merge_gtf_task {
    input {
        Int preemptible_tries = 1
        String sample_id
        Array[File] input_gtfs
        File referenceGenome
        # TSS/PolyA annotations on the input gtfs are respected by default; set true to
        # ignore them (the former non-HiFi merge). No longer gated on --HiFi, since LRAA
        # models TSS/PolyA in both modes.
        Boolean ignore_TSS_POLYA = false
        # An oversimplified contig was never assembled, so there is nothing across
        # the input gtfs to reconcile. Without this, the merge rebuilds a
        # splice graph over its aggregate models and reconstructs them, which moved
        # a measured chrM from 1-16569 to 1-16570 -- one base past the contig end --
        # and replaced the OVSIMP ids with comp-N:iso-N. The merge copies these
        # contigs' records verbatim from the inputs instead, and refuses if the
        # inputs disagree about them.
        String oversimplify = ""
        # LRAA_Globals.config overrides (JSON object), handed to merge_LRAA_GTFs.py as
        # --config_update. Unset: the merge runs on LRAA's defaults.
        String? config_update_json
        String docker
        Int memoryGB
        # Contig/strand units are merged in parallel worker processes. The script
        # runs --CPU auto: the cores the backend actually grants, capped by the
        # memory granted (6 GB budgeted per worker).
        Int cpu = 8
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
        set -ex

        lraa_version="$(LRAA --version | awk '{print $NF}')"
        version_comment="# LRAA version ${lraa_version}"


        # Written to a file with a quoted heredoc, so the shell never sees the JSON.
        config_update_file="$(pwd)/merge_config_update.json"
        cat > "$config_update_file" <<'LRAA_CONFIG_UPDATE_EOF'
~{default="" config_update_json}
LRAA_CONFIG_UPDATE_EOF

      (
      
        merge_LRAA_GTFs.py --genome ~{referenceGenome} \
                           ~{if ignore_TSS_POLYA then "--ignore_TSS_POLYA" else ""} \
                           ~{if select_first([config_update_json, ""]) != "" then "--config_update \"$config_update_file\"" else ""} \
                           ~{if (oversimplify != "") then "--oversimplify '" + oversimplify + "'" else ""} \
                           --CPU auto \
                           --gtf ~{sep=' ' input_gtfs } \
                           --output_gtf ~{sample_id}.LRAA.sc_merged.gtf  > command_output.log 2>&1
      ) || {
             echo "Command failed with exit code $?" >&2
             echo "Last 100 lines of output:" >&2
             tail -n 100 command_output.log >&2
             exit 1
      }

      lraa_merge_header.py \
          --version_comment "$version_comment" \
          --inputs ~{sep=' ' input_gtfs} \
          --output merge_header.txt

      prepend_lraa_merge_header() {
          local path="$1"
          local tmp="${path}.with_lraa_header"
          if [[ -s "$path" ]] && head -n 1 "$path" | grep -qxF "$version_comment"; then
              return
          fi
          cat merge_header.txt "$path" > "$tmp"
          mv "$tmp" "$path"
      }

      prepend_lraa_merge_header ~{sample_id}.LRAA.sc_merged.gtf

      if [[ -f ~{sample_id}.LRAA.sc_merged.gtf.tracking.tsv ]]; then
          prepend_lraa_merge_header ~{sample_id}.LRAA.sc_merged.gtf.tracking.tsv
      fi

    >>>


    output {
        File mergedGTF = "~{sample_id}.LRAA.sc_merged.gtf"
        File? mergedTracking = "~{sample_id}.LRAA.sc_merged.gtf.tracking.tsv"
    }

    runtime {

        predefinedMachineType: machine_type

        preemptible: preemptible_tries
        docker: docker
        cpu: cpu
        memory: "~{memoryGB} GiB"
        disks: "local-disk 200 SSD"
    }

}
