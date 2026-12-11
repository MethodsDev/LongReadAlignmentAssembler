version 1.0

# partition_bam_by_cell_cluster.wdl
# Reusable task for partitioning a BAM file by cell cluster assignments
# Extracts cluster-specific BAMs based on cell barcode clustering information

task partition_bam_by_cell_cluster {
    input {
        Int preemptible_tries = 3
        String sample_id
        File cell_clusters_info
        File inputBAM
        String cell_barcode_tag = "CB"
        # Restrict the EMITTED cluster bams to these references, space-separated as
        # every caller's main_chromosomes is. Empty means emit every reference.
        #
        # This is the ONLY place the run's contig restriction has to be applied on
        # the bam-preparation side: normalization, the cluster merge and the merged
        # normalization all consume THESE bams, so they inherit it. The LRAA calls
        # were already restricted by main_chromosomes on their own.
        #
        # It does NOT change any TPM denominator on the full input bam: that bam is
        # untouched here, so the initial pass still counts the whole library. Each
        # per-cluster LRAA call resolves its own denominator from the cluster bam it
        # is handed (LRAA:2420-2421), so restricting these bams does make those
        # denominators subset-relative -- per cluster, as they already were.
        String main_chromosomes = ""
        # Clusters with fewer cells than this in cell_clusters_info get no bam (0 keeps
        # every cluster). The cluster-guided workflow uses it to skip per-cluster
        # discovery for small clusters; their cells stay in every whole-library step.
        Int min_cells_per_cluster = 0
        # With min_cells_per_cluster set: fail unless clusters at or above it hold at
        # least this fraction of the clustered cells.
        Float min_fraction_cells_kept = 0.0
        String docker
        Int cpu = 8
        Int? memoryGB
    }

    Int disksize = ceil(5 * size(inputBAM, "GB"))

    # Dynamic memory: 0.3× BAM size, floor 16 GiB
    Float bam_size_gib = size(inputBAM, "GiB")
    Float mem_raw_cluster = 0.3 * bam_size_gib
    Int computed_memoryGB = if mem_raw_cluster > 16.0 then ceil(mem_raw_cluster) else 16
    Int effective_memoryGB = select_first([memoryGB, computed_memoryGB])
    # Machine shape (v0.47.1, generated text, identical in every C3D task). cpu: and memory:
    # stay as they are, so miniwdl's reservations do not change; this only names the Terra VM
    # (miniwdl ignores predefinedMachineType). The command's thread count stays on the
    # requested cpu even when the shape has more cores. Batch rejects 8 GiB on c3d-highcpu-4
    # (7.5 GiB passes), hence 7 for that tier: such a request steps up to c3d-standard-4.
    Int shape_cpu = cpu
    Int shape_memGB = effective_memoryGB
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

        BAM="~{inputBAM}"

        # An index is what lets the partitioner FETCH the requested references
        # instead of decompressing the whole library to use a fraction of it. The
        # localized input carries no index of its own -- no caller declares one --
        # so build it here, and only when a restriction is actually in force.
        #
        # Through a symlink because the localized input is read-only and both
        # `samtools index` and faidx write beside their argument. Reuse a .bai that
        # happens to have been localized alongside rather than rebuilding it.
        if [ -n "~{main_chromosomes}" ]; then
            ln -s "~{inputBAM}" restrict_input.bam
            if [ -f "~{inputBAM}.bai" ]; then
                ln -s "~{inputBAM}.bai" restrict_input.bam.bai
            else
                samtools index -@ ~{cpu} restrict_input.bam
            fi
            BAM="$(pwd)/restrict_input.bam"
        fi

        # The Seurat step writes its cluster assignments WITH a header row, and
        # partition_bam_by_cell_cluster.py's format is headerless: the row has two
        # tab-separated fields, so the parser accepts it and invents a cluster named
        # "cluster" holding one barcode named "cell_barcode". No read carries that
        # barcode, so the phantom cluster's bam is header-only, and the per-cluster
        # LRAA run it reaches aborts on count_reads_from_bam's "no reads counted"
        # assertion. The parser now drops the row itself; this strips it here as well
        # so a run against an image built before that fix still completes.
        #
        # Matched on the EXACT header rather than dropped positionally: this input is
        # documented as headerless and the fixed-cluster fixtures have no header, so an
        # unconditional `tail -n +2` would silently discard a real cell's assignment.
        CLUSTERS="~{cell_clusters_info}"
        if [ "$(head -n 1 "$CLUSTERS")" = "$(printf 'cell_barcode\tcluster')" ]; then
            tail -n +2 "$CLUSTERS" > clusters.noheader.tsv
            CLUSTERS="$(pwd)/clusters.noheader.tsv"
            echo "stripped cell_barcode/cluster header from cell_clusters_info" >&2
        fi

        if [ ~{min_cells_per_cluster} -gt 0 ]; then
            awk -F'\t' -v m=~{min_cells_per_cluster} 'NF < 2 || $2 == "" { next } NR==FNR { n[$2]++; next } n[$2] >= m' \
                "$CLUSTERS" "$CLUSTERS" > clusters.min_cells.tsv
            awk -F'\t' -v m=~{min_cells_per_cluster} 'NF >= 2 && $2 != "" { n[$2]++ } END { for (c in n) if (n[c] < m) printf "%s\t%d\n", c, n[c] }' \
                "$CLUSTERS" | sort > clusters_below_min_cells.tsv
            if [ -s clusters_below_min_cells.tsv ]; then
                echo "clusters with fewer than ~{min_cells_per_cluster} cells, no per-cluster bam:" >&2
                cat clusters_below_min_cells.tsv >&2
            fi
            N_ALL=$(awk -F'\t' 'NF >= 2 && $2 != ""' "$CLUSTERS" | wc -l)
            N_KEPT=$(wc -l < clusters.min_cells.tsv)
            echo "cells in clusters with >= ~{min_cells_per_cluster} cells: $N_KEPT of $N_ALL" >&2
            if ! awk -v k="$N_KEPT" -v a="$N_ALL" -v f=~{min_fraction_cells_kept} 'BEGIN { exit !(a > 0 && k > 0 && k / a >= f) }'; then
                echo "ERROR: only $N_KEPT of $N_ALL clustered cells are in clusters of at least ~{min_cells_per_cluster} cells (required fraction ~{min_fraction_cells_kept})." >&2
                echo "Cluster-guided isoform discovery would leave out too many cells, so it is not run." >&2
                echo "Use the LRAA init (pooled pseudobulk) results of this run, or lower min_cells_for_cluster_discovery / min_fraction_cells_cluster_guided." >&2
                exit 1
            fi
            CLUSTERS="$(pwd)/clusters.min_cells.tsv"
        else
            : > clusters_below_min_cells.tsv
        fi
        mkdir partitioned_bams
        cd partitioned_bams/

        (
            partition_bam_by_cell_cluster.py --bam "$BAM" \
                                             --cell_clusters "$CLUSTERS" \
                                             --output_prefix ~{sample_id} \
                                             --cell_barcode_tag ~{cell_barcode_tag} \
                                             ~{if main_chromosomes != "" then "--restrict_to_chromosomes '" + main_chromosomes + "'" else ""} \
                                             --threads ~{cpu} > command_output.log 2>&1
        ) || {
            echo "Command failed with exit code $?" >&2
            echo "Last 100 lines of output:" >&2
            tail -n 100 command_output.log >&2
            exit 1
        }
      
        ls -1 *.bam
    >>>
     
    output {
        # One bam per cluster, ALWAYS -- the script materializes an empty bam for
        # every cluster before dispatching any read, so a cluster with nothing on
        # the retained references still appears here, header-only. That is what
        # keeps this array the same length as the cell lists below when
        # main_chromosomes is set.
        Array[File] partitioned_bams = glob("partitioned_bams/*.bam")
        # Same cluster names and the same sort order as the BAMs above, so index i
        # of each array refers to the same cluster.
        Array[File] partitioned_cell_lists = glob("partitioned_bams/*.cells.txt")
        # cluster <tab> cell count for each cluster left out by min_cells_per_cluster
        File clusters_below_min_cells = "clusters_below_min_cells.tsv"
    }

    runtime {

        predefinedMachineType: machine_type

        preemptible: preemptible_tries
        docker: docker
        cpu: cpu
        memory: "~{effective_memoryGB} GiB"
        disks: "local-disk ~{disksize} SSD"
    }
}
