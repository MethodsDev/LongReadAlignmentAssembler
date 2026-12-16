version 1.0

workflow LRAA_ORF_prediction_wf {
    input {
        String sample_id
        File input_gtf
        File genome_fasta

        # ORF prediction with pyTransdecoder (pyTD). The defaults are pyTD's own.
        Int min_prot_length = 50
        Float max_qvalue = 0.05             # target-decoy q-value for ORFs without homology support
        Boolean retain_multiple_orfs = false # default: the single best ORF per isoform
        Boolean complete_orfs_only = false
        Boolean no_refine_starts = false
        Boolean both_strands = false        # default: search only the isoform's own strand
        String? preset                      # e.g. "mammal"; for fewer than ~1,000 isoforms
        Int cpu = 4

        # TransDecoder-era input, accepted so existing configs still validate; ignored
        # (one ORF per isoform is the default; set retain_multiple_orfs for more)
        Boolean? single_best_only  # !UnusedDeclaration

        # Optional homology retention: ORFs with a hit are kept regardless of the q-value
        File? blast_search_pep
        Float blast_evalue = 0.00001
        Int blast_threads = 4
        String blast_tool = "diamond"  # "diamond" or "blastp"
        File? pfam_search_db

        String docker = "us-central1-docker.pkg.dev/methods-dev-lab/lraa/lraa-orf:latest"
    }

    call LRAA_ORF_prediction_task {
        input:
            sample_id = sample_id,
            input_gtf = input_gtf,
            genome_fasta = genome_fasta,
            min_prot_length = min_prot_length,
            max_qvalue = max_qvalue,
            retain_multiple_orfs = retain_multiple_orfs,
            complete_orfs_only = complete_orfs_only,
            no_refine_starts = no_refine_starts,
            both_strands = both_strands,
            preset = preset,
            cpu = cpu,
            blast_search_pep = blast_search_pep,
            blast_evalue = blast_evalue,
            blast_threads = blast_threads,
            blast_tool = blast_tool,
            pfam_search_db = pfam_search_db,
            docker = docker
    }

    output {
        # Main outputs
        File genome_gff3 = LRAA_ORF_prediction_task.genome_gff3
        File genome_bed_gz = LRAA_ORF_prediction_task.genome_bed_gz
        File genome_bed_tbi = LRAA_ORF_prediction_task.genome_bed_tbi

        # ORFs in isoform (cDNA) coordinates, under TransDecoder's names
        File transdecoder_gff3 = LRAA_ORF_prediction_task.transdecoder_gff3
        File transdecoder_pep = LRAA_ORF_prediction_task.transdecoder_pep
        File transdecoder_cds = LRAA_ORF_prediction_task.transdecoder_cds
        File transdecoder_bed = LRAA_ORF_prediction_task.transdecoder_bed

        # Optional homology outputs
        File? blastp_outfmt6 = LRAA_ORF_prediction_task.blastp_outfmt6
        File? pfam_domtblout = LRAA_ORF_prediction_task.pfam_domtblout

        # pyTD working directory (training set, decoy q-values, homology db)
        File transdecoder_dir_tar_gz = LRAA_ORF_prediction_task.transdecoder_dir_tar_gz
    }
}

task LRAA_ORF_prediction_task {
    input {
        String sample_id
        File input_gtf
        File genome_fasta

        Int min_prot_length
        Float max_qvalue
        Boolean retain_multiple_orfs
        Boolean complete_orfs_only
        Boolean no_refine_starts
        Boolean both_strands
        String? preset
        Int cpu

        File? blast_search_pep
        Float blast_evalue
        Int blast_threads
        String blast_tool
        File? pfam_search_db

        String docker
    }

    command <<<
        set -ex

        # pyTransdecoder (pyTD) from the lraa-orf image
        LRAA_isoforms_to_ORFs.py \
            --genome ~{genome_fasta} \
            --gtf ~{input_gtf} \
            --output_prefix ~{sample_id} \
            -m ~{min_prot_length} \
            --max_qvalue ~{max_qvalue} \
            --cpu ~{cpu} \
            ~{if retain_multiple_orfs then "--retain_multiple_orfs" else ""} \
            ~{if complete_orfs_only then "--complete_orfs_only" else ""} \
            ~{if no_refine_starts then "--no_refine_starts" else ""} \
            ~{if both_strands then "--both_strands" else ""} \
            ~{if defined(preset) then "--preset ~{preset}" else ""} \
            ~{if defined(blast_search_pep) then "--blast_search_pep ~{blast_search_pep}" else ""} \
            ~{if defined(blast_search_pep) then "--blast_evalue ~{blast_evalue}" else ""} \
            ~{if defined(blast_search_pep) then "--blast_threads ~{blast_threads}" else ""} \
            ~{if defined(blast_search_pep) then "--blast_tool ~{blast_tool}" else ""} \
            ~{if defined(pfam_search_db) then "--pfam_search_db ~{pfam_search_db}" else ""}

        # Gzip blastp output if it exists
        if [ -f "~{sample_id}.blastp.outfmt6" ]; then
            gzip "~{sample_id}.blastp.outfmt6"
        fi

        # Tar the pyTD working directory
        tar czf ~{sample_id}.transdecoder_dir.tar.gz ~{sample_id}.cdna.fasta.transdecoder_dir

    >>>

    output {
        # Main genome-coordinate outputs
        File genome_gff3 = "~{sample_id}.cdna.fasta.transdecoder.genome.gff3"
        File genome_bed_gz = "~{sample_id}.cdna.fasta.transdecoder.genome.bed.gz"
        File genome_bed_tbi = "~{sample_id}.cdna.fasta.transdecoder.genome.bed.gz.tbi"

        # ORFs in isoform (cDNA) coordinates, under TransDecoder's names
        File transdecoder_gff3 = "~{sample_id}.cdna.fasta.transdecoder.gff3"
        File transdecoder_pep = "~{sample_id}.cdna.fasta.transdecoder.pep"
        File transdecoder_cds = "~{sample_id}.cdna.fasta.transdecoder.cds"
        File transdecoder_bed = "~{sample_id}.cdna.fasta.transdecoder.bed"

        # Optional homology outputs
        File? blastp_outfmt6 = "~{sample_id}.blastp.outfmt6.gz"
        File? pfam_domtblout = "~{sample_id}.pfam.domtblout"

        # pyTD working directory (training set, decoy q-values, homology db)
        File transdecoder_dir_tar_gz = "~{sample_id}.transdecoder_dir.tar.gz"
    }

    runtime {
        docker: docker
        disks: "local-disk " + ceil(4 * size(genome_fasta, "GB") + 4 * size(input_gtf, "GB") + 4 * size(blast_search_pep, "GB") + 4 * size(pfam_search_db, "GB") + 50) + " HDD"
        cpu: if defined(blast_search_pep) && blast_threads > cpu then blast_threads else cpu
        memory: "32G"
    }
}
