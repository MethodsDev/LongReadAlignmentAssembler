import logging
import os

## global vars / constants

SPACER = "???"

DEBUG = False

LRAA_MODE = "unset"  # options ("ID", "QUANT-ONLY", "MERGE")

# Identifies how splice-graph coverage normalization was performed. It appears in
# the names of the normalized bam and its work directory, so a cache produced by
# a different method is never mistaken for a current one.
#
# BUMP THIS whenever normalize_bam_by_strand.py changes which reads it keeps or
# what it records on them. Nothing downstream can detect a stale cache on its
# own: a bam from the read-start-binning era carries no XW tag, and an absent
# tag legitimately means "weight 1", so its distorted counts would be consumed
# in silence.
#
#   startbin1  read starts binned per 100 bp, each bin capped, no weights
#   cov1       depth-targeted sampling, scarce junctions kept whole, XW weights
#   cov2       two independent meanings, because the branches below were developed in
#              parallel and both bumped cov1. On devel: the strand split first drops
#              secondary, supplementary, duplicate, qcfail and unmapped records, and any
#              alignment carrying an intron longer than max_intron_length. On the
#              normalization branch: depth and junction support are measured only over the
#              records the consumer actually reads.
#   cov3       normalization branch only -- as its cov2, plus the consumer's min_per_id
#              floor.
#   cov4       normalization branch only -- adds the mapping-quality floor and the
#              improper-pair, duplicate and qcfail rejections.
#   cov5       both of the above, and measurement no longer reimplements the retention
#              rules: it calls Util_funcs.quant_discard_reason, the one policy
#              quantification itself consumes, which additionally excludes unmapped,
#              unplaced and long-intron records. Counting records the consumer discards
#              measured a coverage level nothing downstream has -- 8% of reads on an ONT
#              chr20 bam from the identity floor alone, and mapping quality bites hardest
#              when set, since multimapping reads carry MAPQ 0 at exactly the paralogous
#              loci where thinning decisions matter most. Neither cov2 nor cov4 describes
#              this, so reusing either token would be a stale hit rather than a miss.
#   cov6       both of the above, and the XW weight now COMPOUNDS with any weight the
#              input record already carried instead of overwriting it. Thinning an
#              already-thinned bam composes two acceptance rates, so a record kept at p1
#              and then at p2 stands for 1/(p1*p2); cov5 wrote 1/p2 and discarded the
#              first factor, under-weighting every such record in the splice graph, which
#              honours the tag unconditionally. A cov5 artifact of an untagged input is
#              byte-identical under cov6 -- absent tag means weight 1 -- but its name
#              cannot say whether its input was tagged, so the token has to change.
SPLICE_GRAPH_NORMALIZATION_METHOD = "cov6"

# The identity floor --HiFi imposes, as ONE definition. Two processes resolve it:
# LRAA's own preset (_apply_hifi_config_overrides), and pylib/ChunkedRun.py when
# it is invoked directly rather than through the driver -- which is what a
# by_chunk WDL task does. Those two disagreeing is not a smaller answer: prep
# selected cuts, priced severed reads and normalized at 80 while every stage-5
# worker filtered at 97, and a shared-cut-plan consumer refused the plan its
# LRAA-driven emitter had selected. So the value lives here rather than as a
# literal in either caller.
HIFI_MIN_PER_ID = 97.0

# --pasa_mode: assemble transcript alignments that are fragments of longer
# transcripts (ESTs, partial cDNAs, fragmented or staggered reads), as PASA does.
# Spliced reads that share an intron are chained into longer models; everything
# else (unspliced reads, EM, polyA handling, isoform filters) runs as usual.
#
# PASA_MODE_ARGS are CLI flags the switch turns on; a flag the user typed explicitly
# keeps the user's value. PASA_MODE_CONFIG is applied after the HiFi preset and
# before --config_update, so an explicit config file still has the last word.
PASA_MODE_ARGS = {}

PASA_MODE_CONFIG = {
    "restrict_asm_to_collapse": False,  # chain overlapping compatible reads...
    "chain_requires_shared_intron": True,  # ...but only spliced reads sharing an intron
    "snap_terminal_overhang_fuzz": 20,  # PASA's terminal fuzz (fuzzlength)
    # a chained model need not have any read spanning its whole intron chain
    "min_FSM_reads_novel_isoform": 0,
}

# --preassembled_input: the alignments are already assembled transcripts (Trinity,
# StringTie, ...), not long reads. One such transcript is evidence enough for an
# intron or an isoform, so the read minimums drop from 2 to 1. Long-read RNA-seq
# keeps the defaults. Applied like PASA_MODE_CONFIG; an explicit --min_reads_novel
# or --config_update still wins.
PREASSEMBLED_INPUT_CONFIG = {
    "min_intron_support": 1,
    "min_reads_novel_isoform": 1,
    "min_unique_reads_novel_isoform": 1,
    "min_FSM_reads_novel_isoform": 1,
    "junction_clean_min_reads": 1,
}

# below DEBUG: per-read messages, logged under --debug only with
# debug_log_level TRACE
TRACE = 5
logging.addLevelName(TRACE, "TRACE")

config = {
    #########################
    # read alignment criteria
    "HiFi": False,  # set to True when --HiFi is used; enables HiFi-specific filtering
    # The non-HiFi floor. --HiFi raises it to HIFI_MIN_PER_ID above.
    "min_per_id": 80,
    "min_mapping_quality": 0,  # used during isoform discovery; lets multi-mapping reads (mapq=0) inform splice-graph and isoform structure (e.g., paralog-cluster genes)
    "min_mapping_quality_for_final_quant": 0,  # default to retaining MAPQ 0 alignments during final quant; callers can raise this threshold if desired
    # CPU budget, and the two things the old "num_threads_per_worker" conflated. The
    # budget is the total for the invocation; "tool_threads" is what a unit worker may
    # pass to a native tool (samtools -@, minimap2 -t); "component_workers" is how many
    # processes it may fork for large multipath-graph components, 0 meaning none. All
    # three are derived from --cpu_budget by pylib/CpuBudget.py, never set independently.
    "cpu_budget": 1,
    "tool_threads": 1,
    "component_workers": 0,
    "try_correct_alignments": True,
    "max_softclip_realign_test": 20,
    "min_softclip_realign_test": 5,
    "min_frac_alignments_pass_per_id_check": 0.9,
    "min_total_alignments_engage_frac_per_id_check": 1000,
    "read_aln_gap_merge_int": 10,
    "max_intron_length": 200000,
    # rDNA-cassette masking (see pylib/RdnaMask.py). Reads whose alignment overlaps
    # a hit of the mask fasta against --genome are excluded everywhere
    # quant_discard_reason is consulted -- coverage normalization, splice-graph
    # construction, and read-to-transcript assignment alike. On by default because
    # a run that hits one of these loci pays the cost regardless of whether the
    # investigator was looking for it; --no_rdna_mask opts out.
    "rdna_mask_enabled": True,
    # None -> the rDNA unit bundled for genome_build (pylib/GenomeBuild.py); set it (or
    # --rdna_mask_fasta) to use another sequence, also under genome_build "none".
    "rdna_mask_fasta": None,
    # Bases of clearance added on each side of a cassette-vs-genome alignment hit
    # before it becomes an excluded region, absorbing alignment-boundary slop
    # (indels, soft-clips) at the edge of a real rDNA-homologous span.
    "rdna_mask_pad": 500,
    # A cassette-vs-genome hit must clear BOTH floors to become part of the mask,
    # or a single short, coincidentally-homologous alignment -- unavoidable at
    # genome scale -- would exclude a region indistinguishable from a real
    # rDNA-repeat-unit copy. Real copies observed on the reference genomes tested
    # span 1-44 kb at effectively full identity, so both floors sit far below any
    # genuine hit and only ever reject noise. See RdnaMask._sam_hit_spans.
    "rdna_mask_min_hit_length": 200,
    "rdna_mask_min_per_id": 80,
    # Minimum overlap, in bases, between a read's alignment and the mask before
    # the read is discarded (see RdnaMask.read_overlaps_mask). Every excluded
    # region already carries rdna_mask_pad bp of padding specifically to absorb
    # boundary slop around a genuine hit, so a read that only grazes that padding
    # is far more likely an ordinary read from adjacent unique sequence than one
    # implicated in the locus's multi-mapping ambiguity; a read genuinely inside
    # a masked repeat copy overlaps by its whole aligned length and clears this
    # trivially, so the floor only ever spares boundary-adjacent reads.
    "rdna_mask_min_overlap_bp": 50,
    # NOT a CLI setting. Populated once per LRAA invocation, immediately after
    # --genome is resolved, from RdnaMask.build_rdna_mask_bed +
    # RdnaMask.load_mask_bed: a {contig: IntervalTree} mask, or None when masking
    # is disabled or found nothing for this genome. quant_discard_reason reads it
    # here so every consumer converges on one built-once mask without threading it
    # through every call site by hand.
    "rdna_mask_intervals": None,
    # The genome build preset (pylib/GenomeBuild.py, resources/genome_builds/): picks the
    # bundled rDNA unit, the bundled count-only immune gene set used when a run has no
    # annotation, the organism (MHC gene names) and the chromosome lengths --genome is
    # checked against at startup. "human-GRCh38", "mouse-GRCm39", "mouse-GRCm38",
    # "arabidopsis-TAIR10", or "none" (synthetic or targeted references, assemblies
    # with no preset: no rDNA mask, no immune fallback, no length check). Each piece can
    # be overridden: rdna_mask_fasta, count_only_genes_fallback_gtf, organism.
    "genome_build": "human-GRCh38",
    # Follows genome_build ("human", "mouse", "arabidopsis"; None under "none") unless
    # set. Set alone, without genome_build, it picks that organism's default build
    # (human-GRCh38, mouse-GRCm39; other names: none), as before genome_build existed.
    "organism": "human",
    #
    ####################################
    # count-only immune genes (pylib/CountedGenes.py, docs/count_only_immune_genes.md)
    # Immunoglobulin, T-cell-receptor and MHC genes recognized in the annotation are
    # masked from isoform identification and quantification, like rDNA, and their reads
    # are counted separately, by exon overlap, with no identity floor, intron limit or
    # EM; the counts are folded into the run's outputs. "auto" (default): on when the
    # genome_build preset bundles immune genes (human, mouse), off for
    # arabidopsis-TAIR10 and none, in every mode (de novo, ref-guided, quant-only).
    # true / false: on or off whatever the build (true
    # under none needs an annotation: --gtf, count_only_genes_gtf or
    # count_only_genes_fallback_gtf).
    "count_only_immune_genes": "auto",
    # With no annotation at all (de novo) and count_only_genes_gtf unset, use the immune
    # gene set bundled for genome_build (resources/genome_builds/<build>/
    # immune_genes.gtf.gz), or count_only_genes_fallback_gtf when set. False: none.
    "count_only_genes_builtin": True,
    "count_only_genes_fallback_gtf": None,
    # Annotation to recognize the genes in when --gtf is not it, e.g. a quant-only run
    # against LRAA's own GTF, which names only the genes that had reads and so cannot
    # give locus spans. None: --gtf.
    "count_only_genes_gtf": None,
    # Further genes to count this way: names or gene ids, separated by spaces or commas.
    "count_only_gene_names": None,
    # How each set of count-only genes is masked: "exon" masks the exons of each gene's
    # transcripts, "gene_span" its whole span. IG/TR genes (pseudogene segments
    # included) use exons, so the other genes inside the IG/TR loci (PRAME, ZNF280A/B,
    # PRSS1/2, VPREB1, IGLL5, lncRNAs) are assembled as usual; reads between segments
    # (intronic, rearranged V(D)J pieces) are not masked. MHC genes use gene spans, so
    # their intronic and allele-divergent reads are masked too, while the other genes of
    # the MHC region (TAP1/2, PSMB8/9, complement, ...) are still assembled. Sets: ig_tr,
    # mhc, user (count_only_gene_names).
    "count_only_mask_method": {"ig_tr": "exon", "mhc": "gene_span", "user": "gene_span"},
    # IG/TR genes by annotation type (gene_type, or gene_biotype): GENCODE/Ensembl
    # IG_*_gene / TR_*_gene and their pseudogene types (pseudogene segments are masked
    # and counted on their own models, unless an exon overlaps a gene that is not
    # counted), and RefSeq-style C_region / V_segment / ... types.
    "count_only_ig_tr_gene_type_regex": (
        r"^(IG|TR)_((C|V|D|J|LV)_)?(gene|pseudogene)$"
        r"|^(C_region|[VDJ]_segment)(_pseudogene)?$"
    ),
    # Locus of an IG/TR gene, by gene name (case-insensitive, so human IGHV1-2 and mouse
    # Ighv1-2 both match; mouse TRG genes are Tcrg-*). TRA and TRD share one locus. With
    # no type attribute on a gene, these names are also how it is recognized, so they
    # require a digit after the segment letter and name the constant genes exactly:
    # TRADD, TRDN, IGHMBP2 and IGLL1 are not IG/TR genes.
    "count_only_ig_tr_loci": {
        "IGH": r"^IGH(V\d|D\d|J\d)|^IGH(M|D|E|EP\d|GP|G\d\w?|A|A\d)$",
        "IGK": r"^IGK(V\d|J\d)|^IGKC$",
        "IGL": r"^IGL(V\d|J\d)|^IGLC\d?$",
        "TRA_TRD": r"^TRA(V\d|J\d)|^TRAC$|^TRD(V\d|D\d|J\d)|^TRDC$",
        "TRB": r"^TRB(V\d|D\d|J\d)|^TRBC\d?$",
        "TRG": r"^TRG(V\d|J\d|JP\d?$)|^TRGC\d$|^TCRG-(V|J|C)\d",
    },
    # IG/TR constant genes by name, for annotations without a type attribute (a type
    # *_C_gene / C_region says it directly). The counter gives a read covering a
    # constant gene to it before any V, D or J segment.
    "count_only_ig_tr_constant_name_regex": (
        r"^(IGH(M|D|E|A\d?|G\d\w?)|IGKC|IGLC\d?|TRAC|TRDC|TRBC\d?|TRGC\d|TCRG-C\d)$"
    ),
    # MHC genes counted this way, by organism. Explicit names, not a prefix: HLA-DMA/DMB/
    # DOA/DOB are conserved and keep their isoform analysis, and the mouse H2- prefix
    # also names unrelated genes of the region (H2-Ke6 is Hsd17b8, H2-Ke2 is Pfdn6).
    "count_only_mhc_gene_names": {
        "human": [
            "HLA-A", "HLA-B", "HLA-C", "HLA-E", "HLA-F", "HLA-G", "HLA-DRA", "HLA-DRB1",
            "HLA-DRB3", "HLA-DRB4", "HLA-DRB5", "HLA-DQA1", "HLA-DQA2", "HLA-DQB1",
            "HLA-DQB2", "HLA-DPA1", "HLA-DPB1",
        ],
        "mouse": [
            "H2-K1", "H2-D1", "H2-L", "H2-Q1", "H2-Q2", "H2-Q4", "H2-Q6", "H2-Q7",
            "H2-Q10", "H2-T3", "H2-T10", "H2-T22", "H2-T23", "H2-T24", "H2-Aa",
            "H2-Ab1", "H2-Eb1", "H2-Eb2", "H2-Ea",
        ],
    },
    # aligned bases a read needs in a count-only gene's span to be taken out of the
    # isoform analysis (a read whose alignment covers a masked span from start to end is
    # taken out whatever the span's length), and exonic bases it needs to be counted on
    # a transcript
    "counted_genes_min_overlap_bp": 50,
    # fraction of a masked read's aligned bases that must be exonic to count it on a
    # transcript; the rest (mostly intronic reads) go to the gene-body counts, if on
    "counted_genes_min_exonic_frac": 0.5,
    # NOT settings: the stranded mask BED and the intervals loaded from it, set once by
    # the top-level run (and per chunk, in the chunk's coordinates, by ChunkedRun).
    "counted_genes_mask_bed": None,
    "counted_genes_mask_intervals": None,
    #
    ####################################
    # splice graph construction criteria
    "min_SE_read_ME_exon_overlap_pct": 50,  # min % of SE read length that must overlap with ME exon to filter out SE read
    # default tuned for not HiFi (e.g., ONT); HiFi mode overrides to 0.01 via --HiFi
    "min_alt_splice_freq": 0.03,
    "min_alt_unspliced_freq": 0.01,
    "min_feature_frac_overlap": 0.50,
    "max_exon_spur_length": 14,  # maximum terminal exon spur length; HiFi sets 13
    "aggregate_adjacent_splice_boundaries": True,
    "aggregate_splice_boundary_dist": 5,
    "aggregate_splice_boundary_max_rel_support": 0.2,  # inclusive; collapse only when alt/top support <= this. 1.0 = legacy unconditional collapse
    "fracture_splice_graph_at_input_transcript_bounds": True,
    # MERGE mode only (where the flag above is off): an input terminal exon that reaches
    # into another input's intron is an alternative terminal exon, not a partial model,
    # but the unfractured merge graph has no segment boundary there and mapping drops the
    # under-covered overhang. When at least merge_overhang_min_sources source GTFs carry
    # the same intron chain with such a terminus in one alt-site window, the window's
    # consensus coordinate is added as a fracture point. Termini already on a TSS/PolyA
    # site are left to those nodes.
    "merge_fracture_recurrent_overhang_termini": True,
    "merge_overhang_min_sources": 2,
    "merge_overhang_density_radius": 5,  # bp; consensus = densest end within this radius
    # MERGE mode only: trim a model's end onto a TSS/PolyA node anywhere within the whole
    # max_dist_between_alt_{TSS,polyA}_sites of it (not half), so a model with no call of
    # its own does not survive as a near-duplicate of the site-anchored one.
    "merge_trim_to_boundary_full_alt_site_window": True,
    "max_path_nodes_per_component": 1000,  # max number of path graph nodes per connected component
    # transcript reclustering (gene definition) criteria
    # gene reclustering overlap thresholds
    "min_recluster_overlap_shorter_iso_frac": 0.50,  # (overlap_len / shorter_transcript_len) >= this to connect isoforms in second-stage graph
    "min_recluster_overlap_longer_iso_frac": 0.20,  # also require (overlap_len / longer_transcript_len) >= this to avoid linking large multi-exon to long single-exon with tiny shared portion
    # shared splice junctions as gene evidence. Denominator is the SMALLER intron
    # count of the pair, so a fragmentary model is judged on how much of its OWN
    # splice pattern agrees. Both conditions must hold. Isoforms with identical intron
    # chains are one gene unconditionally and are subject to NEITHER threshold.
    "min_recluster_shared_intron_frac": 0.20,  # shared_introns / min(intron count) > this to connect isoforms
    # Floor on the shared COUNT. The fraction alone is met by ONE shared junction
    # whenever the smaller isoform has <= 4 introns, which is enough for a single
    # fragment to bind two neighbouring genes together. Measured over four contigs,
    # raising this from 1 to 2 gave up 16 of 42 recovered gene ids and avoided 8 of 10
    # added fusions -- an exchange rate of 13:1 rather than 4.2:1.
    "min_recluster_shared_introns": 2,
    # community clustering (Leiden) for transcript→gene reassignment
    "use_community_clustering": True,     # enabled by default; use Leiden communities within initial clusters
    "community_resolution": 0.2,          # Leiden resolution parameter (higher → more, smaller communities)
    "community_random_seed": 42,          # seed for deterministic Leiden partitions
    # safety valve for very large overlap components: skip community clustering when too large
    "max_transcripts_for_community_clustering": 1500,  # if an initial cluster exceeds this size, fall back to lightweight overlap-based DSU reclustering
    #
    ############
    # TSS config
    # ON for every platform as of v0.37.0, paired with
    # strip_polyA_on_proximal_window below. The two are coupled: a read carrying
    # a polyA tail cannot define a polyA site while the tail is still attached,
    # because max_soft_clip_at_PolyA is 0, so inference without the strip fix is
    # inert on untrimmed data and the strip fix without inference has no consumer.
    #
    # MEASURED on SGNex MCF7 (real untrimmed human ONT, chr1/2/12), which is the
    # authoritative substrate for ONT decisions here. Counting polyA sites that
    # land within 10 bp of a GENCODE annotated 3' end, against a background of
    # the same sites shifted 20-60 kb:
    #
    #   inference off (previous default)     0 sites   -- none are built at all
    #   inference on, strip off            178 accurate of 206   (86.4%, bg 0.5%)
    #   inference on, strip on           2,339 accurate of 3,222 (72.6%, bg 0.4%)
    #
    # 13x more correctly placed sites. The per-site rate falls only because 15x
    # more sites are admitted; the absolute count of accurate ones rises, and at
    # 72.6% against a 0.4% background these are overwhelmingly real cleavage
    # sites rather than noise. Transcript level on the same runs: exact GENCODE
    # matches 2,009 -> 2,206 (+9.8%), sensitivity flat at 7.0%, precision
    # 32.2% -> 30.4%.
    #
    # The five-dataset Sequins/SIRV benchmark scores this -0.026 median F1strict
    # and is NOT the basis for the default. Those FASTQs are pychopper-processed,
    # so an alignment's 3' end is set by upstream trimming rather than by the
    # molecule, the strip fix is inert on them by construction (whole-clip and
    # proximal-window agree to within 20 reads in 20,000), and their read
    # boundaries are dirtier than the spike-in design suggests. A whole-structure
    # metric that requires exact termini therefore penalises any terminus change
    # there whether or not it is an improvement.
    #
    # infer_TSS was previously along for the ride: with only the whole-clip rule
    # it moved 3 of 2,206 exact matches on MCF7, because a raw ONT 5' clip is
    # adapter plus primer and only 0.03% of reads could define a TSS at all.
    # min_proximal_untemplated_G_at_TSS below is the 5' counterpart to the polyA
    # strip and closes that: eligibility on raw MCF7 goes 0.02% -> 29.91% and the
    # run calls 371 TSS sites where it previously called zero.
    "infer_TSS": True,  # include TSS feature in read path assignments
    "max_dist_between_alt_TSS_sites": 50,
    "min_alignments_define_TSS_site": 5,
    # Read starts are grouped into sites around peaks picked greedily by count, each
    # taking every unclaimed start within max_dist_between_alt_{TSS,polyA}_sites. Two
    # peaks closer than twice that window then split the starts between them by pick
    # order, not distance: AIF1 (PBMC) 31616043 was picked first and took the starts
    # 3-10 bp from 31615991, leaving that site 545 of its ~1,100 reads. With this on,
    # the peaks are picked the same way and each start then goes to the nearest peak
    # within the window (ties: the earlier-picked peak). Applies to TSS and PolyA.
    "site_grouping_nearest_peak": False,
    # TSS and PolyA: > 0 picks each site in two steps -- the read-end position with the
    # most read ends within +/- this many bases names a neighbourhood, and the site is
    # the tallest base inside it -- instead of the tallest single base. 0 = off.
    # See Splice_graph.aggregate_sites_within_window.
    "site_position_dense_window": 0,
    # After TSS / PolyA sites are placed, a segment break that exists only because an
    # input transcript (a reference, or a model being re-mapped) starts or ends there no
    # longer blocks merging unbranched exon segments when it lies within
    # max_dist_between_alt_{TSS,polyA}_sites inward of a site. Removing every such break
    # in the full window keeps the segment next to the site at least that long, so a read
    # or model ending up to half the window short of the site still covers half of it
    # (min_feature_frac_overlap) and lands directly against the site node. Breaks at
    # introns and at other sites stay. See
    # Splice_graph._merge_neighboring_proximal_unbranched_exon_segments.
    "merge_segment_breaks_near_sites": False,
    # Models this run assembled take a TSS / PolyA node that sits directly against their
    # terminal graph node within max_dist_between_alt_{TSS,polyA}_sites / 2 of their end,
    # as reads already do (LRAA._snap_nearby_boundary_features_to_path), and their end
    # moves out onto it. Reference and imported models keep their coordinates and are
    # not given the node. See LRAA.assign_transcripts_paths_in_graph.
    "snap_models_to_adjacent_sites": False,
    # The combined graph built after the ME and SE passes (sg_all) takes its TSS/PolyA
    # sites as given instead of calling and filtering them again from all reads. The
    # sites are the ME graph's, plus the SE graph's where no ME site of that kind lies
    # within max_dist_between_alt_{TSS,polyA}_sites / 2; an SE model whose flagged end
    # lies that close to an ME site is moved onto it. Each site's read support is
    # recounted from all reads (read ends assigned to the nearest site within the
    # alt-site window). Re-running the site filters on the larger read set used to
    # reverse the ME graph's verdicts, so models lost their TSS/PolyA there.
    "combined_graph_fixed_sites": False,
    # An SE model (from the unspliced-read pass) that overlaps ME models on its strand is
    # kept only if its assembly read support (read weight of the reads its pass built it
    # from) is at least this fraction of the best-supported overlapping ME model's.
    # Applied right after the SE pass, so a dropped model never
    # reaches the combined graph: no sites, no segment cuts, no competition for reads in
    # the draft quant. SE models that overlap no ME model, or overlap a single-exon input
    # (reference) transcript, are exempt. 0 disables.
    "min_SE_to_overlapping_ME_support_ratio": 0.05,
    # Instead of building the combined graph from all reads, keep the ME pass's graph
    # and layer the SE models (and, ref-guided, the reference transcripts) into it:
    # their ends fracture the graph, single-exon spans get exon nodes where none
    # exist, and their flagged ends become sites unless an ME site of that kind lies
    # within max_dist_between_alt_{TSS,polyA}_sites / 2 (the SE end then moves onto
    # it, as with combined_graph_fixed_sites). The ME graph's sites, their read
    # support and verdicts stand as they are; nothing is re-called or re-filtered.
    # A site from the SE pass alone ends unspliced paths only. All reads are then
    # assigned paths in that graph. Takes precedence over combined_graph_fixed_sites.
    "combined_graph_reuse_ME_graph": True,
    # With combined_graph_reuse_ME_graph: an SE-only PolyA site may also end spliced
    # paths when a spliced model ends within max_dist_between_alt_polyA_sites / 2 of it
    # and an unspliced model ending there lies inside that model's terminal exon (the
    # unspliced reads are its 3' fragments). Many real polyA sites are reached almost
    # only by unspliced reads, too few spliced reads to make an ME site.
    "combined_graph_SE_polyA_endorse_spliced": True,
    # With combined_graph_reuse_ME_graph: the ME pass's TSS and PolyA sites also count
    # the ends of unspliced reads lying within the exon coverage of spliced reads (up to
    # half the site window may overhang at each end); they add ends only, no coverage or
    # introns. Unspliced 3' fragments are most of the read ends at many real sites.
    "ME_graph_sites_count_compatible_unspliced_reads": True,
    # With the key above: an unspliced read's end counts only where a spliced read also
    # ends within half the site window (adds support, never creates a site alone).
    # True: everywhere; "in_introns": only for ends inside an intron (see the next key),
    # elsewhere unspliced ends count freely; False: never required.
    "ME_graph_unspliced_ends_require_spliced_end": "in_introns",
    # With "in_introns" above, which introns: "annotated_and_reads" (default: guide/reference introns on the
    # strand, minus bases inside any guide exon, plus the introns of spliced reads with at least
    # min_intron_support reads, i.e. those the ME pass builds isoforms from) or "annotated" (guide introns only).
    "ME_graph_unspliced_ends_intron_source": "annotated_and_reads",
    # With the key above: how unspliced reads' 5' ends count toward ME graph TSS sites.
    # True: like spliced reads' (they can make a site); False: not at all;
    # "support_only": TSS sites are called from spliced reads alone, then unspliced 5'
    # ends within half the site window add read support to them; they never make a TSS.
    # A TSS of unspliced reads alone comes from the SE pass, and only where no ME TSS
    # lies within half the window (_combine_ME_SE_sites). Unspliced 5' ends are mostly
    # 5' truncations in 3' data; counted before the site floor they lifted truncation
    # points with a few spliced starts into CAGE-poor TSS sites (2026-12-26).
    "ME_graph_sites_count_unspliced_TSS": "support_only",
    # With combined_graph_reuse_ME_graph: also give exon nodes to the parts of the SE
    # graph's exon segments the reused graph does not cover (no sites, no fracturing),
    # so unspliced reads there are assigned paths instead of none or a spacer.
    "combined_graph_reuse_ME_graph_SE_segments": False,
    "max_soft_clip_at_TSS": 0,
    # Length of a leading untemplated-G run to strip before judging a TSS. Reverse
    # transcriptase adds these opposite the cap during template switching, so they
    # mark a genuine transcript start; with max_soft_clip_at_TSS at 0 they instead
    # disqualify the read. Measured on chr20: 83.8% of primary alignments are clipped
    # at their 5' end, the first clipped base is G in 99.9%, 96.5% are pure G runs of
    # three or fewer, and none of 257,880 clipped bases matches the reference beyond
    # the alignment. Enabled by default on that evidence.
    #
    # Honest caveat for whoever tunes this next. On chr20 de novo the strip cost 13
    # true chains and gained none; 13 of 17 lost chains had a strict subset emitted in
    # their place, so the mechanism of the loss is truncation. Untemplated G's mark
    # where reverse transcription terminated rather than where the cap is, and for a
    # degraded transcript RT stops internally and still adds them, so some admitted
    # ends are internal. The biology justifies stripping; the chromosome-scale chain
    # count did not. 0 disables the stripping and restores the pre-0.18.3 behaviour.
    "max_untemplated_G_at_TSS": 3,
    #
    # Companion to the key above, for clips the key above cannot reach. That one
    # asks whether the WHOLE clip is a short pure G run; this one asks whether the
    # run of G's TOUCHING THE ALIGNMENT is at least this long, however much
    # adapter and primer sits beyond it. On ONT cDNA the clip is adapter + primer
    # + G run at a median of 80 bp, so the whole-clip form essentially never
    # fires: 139 of 470,290 MCF7 reads, which call ZERO TSS sites.
    #
    # 3 because THREE is the template-switch signature, not a free constant:
    # reverse transcriptase adds three non-templated C's on reaching the cap and
    # the SQK-DCS109/PCS109 strand-switching primer's GGG anneals to them. A
    # fourth G is the explainable variant rather than stronger evidence -- it
    # arises when only two of the primer's G's anneal to the three C's, leaving
    # one C to template an extra G.
    #
    # Together with the key above the rule reads: admit a read when the proximal
    # run is >= this, whatever follows it, or when the clip is nothing but G's.
    # One principle -- the whole clip must be ACCOUNTED FOR. With the signature
    # present, the rest is adapter; without it, there must be no unexplained
    # sequence at all.
    #
    # The threshold trades recall against terminal-vertex precision, and both
    # ends are defensible. MEASURED on MCF7 chr20 against FANTOM5 CAGE caps
    # (score>=100), which unlike GENCODE can credit a novel start:
    #   >= 4  ->  90 sites, 63 cap-backed (70.0%), background 0.00%
    #   >= 3  -> 371 sites, 109 cap-backed (29.4%), background 0.54%
    # So 3 recovers 46 more genuine starts and admits 235 more sites without cap
    # support. Some of those will be MCF7-specific starts FANTOM5 never sampled;
    # the rising background says not all of them are. A wrong TSS becomes a graph
    # terminal and truncates every model through the locus, so raise this to 4 if
    # precision at the terminus matters more than completeness.
    #
    # Kit-coupled: it means "the primer's own G count", not the literal 3. A
    # different strand-switching primer needs a different value. 0 disables it,
    # leaving only the whole-clip rule above.
    "min_proximal_untemplated_G_at_TSS": 3,
    "min_TSS_iso_fraction": 0.05,  # during initial TSS definition, require for a 'gene' that a TSS has at least this fraction of TSS-candidate gene reads assigned.
    "TSS_window_read_enrich_len": 50,
    "TSS_window_read_enrich_factor": 5,
    #
    ## - alt TSS isoform pruning
    # during splice graph construction: walking exon segments from a more dominant site, removing less supported sites below fraction of dominant
    # during isoform resolution: comparing isoform i that contains j, j >= this frac of i TSS read support
    "max_frac_alt_TSS_from_degradation": 0.20,
    # to retain j TSS when comparing to i TSS, j TSS must have >= read support fraction of all gene reads
    #
    ## - cap signature at alt TSSs (prune_uncapped_alt_TSS on by default since v0.46.0)
    # A read whose 5' end is a capped RNA end carries ONE more untemplated G than the
    # library's uncapped reads: reverse transcriptase adds a C opposite the cap.
    # Measured (__TSS_5prime_Completeness/cap_signature_other_datasets): sc Kinnex
    # 0 -> 1 G (reads at annotated TSSs 65% PBMC / 42% FTD nuclei vs 1-2% in the body),
    # bulk PacBio 1 -> 2 (74% vs 6-7%), ONT PCS109 3 -> 4 (28-29% vs 3%); uncapped
    # SIRVs 3% vs 2%. A 5' truncated read starts at a pile-up that looks like a TSS
    # but lacks the extra G, which is what the FTD neuronal "downstream TSS" sites
    # look like (median 1% capped vs 48% at their upstream sites).
    #
    # When on, an alternative TSS met on the degradation walk downstream of a capped
    # site (the walk below max_frac_alt_TSS_from_degradation uses) is pruned when its
    # own reads are rarely capped, whatever its read support; one that is capped is
    # exempt from the support-ratio pruning (protect_capped_alt_TSS). A gene's
    # upstream-most site is never judged, so uncapped spike-ins and libraries without
    # the signature keep their starts.
    #
    # The baseline G count is estimated per splice graph from spliced read starts away
    # from any TSS peak (TSS_cap_G_baseline "auto", or an int). The rule switches itself
    # off where peak and non-peak starts don't differ by min_TSS_cap_signal_delta
    # (no signature: trimmed reads, simulations, MORFs). An untemplated G that matches the
    # genome aligns instead of being clipped, which moves the read's start 5' by one base
    # and hides the G: a read is capped when its visible clipped G run exceeds the
    # baseline, uncapped when it would not even counting the genomic G's at its first
    # aligned bases, and otherwise not informative (TSS_cap_calibration.cap_call). Before
    # 2026-12-28 the test looked at the genomic base just 5' of the observed start,
    # which is one base off for exactly those reads: at a TSS preceded by a genomic G
    # the capped reads counted as uncapped.
    #
    # MEASURED, de novo, chromosome scale, off -> on (v0.46.0 branch):
    #   FTD nuclei chr19     TSS sites 983 -> 851, in CAGE 39.6 -> 47.5%; 178 lost
    #                        (15 in CAGE); neuron "downstream TSS" switch sites 9 -> 1
    #                        (the one left is 52% capped)
    #   PBMC chr22           586 -> 548, in CAGE 52.9 -> 58.0%; 49 lost (1 in CAGE);
    #                        its downstream switch sites all kept (16/16)
    #   BT474 PacBio chr19   active at baseline 1 G; multi-exon models 4687 -> 4685,
    #                        GENCODE matches unchanged; +14 TSS (13 at CAGE peaks)
    #   MCF7 ONT chr19       active at baseline 3 G; output identical
    #   SIRVs, Arabidopsis   inactive; output identical
    #   simulation
    "prune_uncapped_alt_TSS": True,
    # Every read-defined TSS needs cap evidence: a site not within
    # max_dist_between_alt_TSS_sites of a guide transcript's 5' end is called only with
    # at least min_new_TSS_capped_reads capped reads and min_TSS_cap_frac of its
    # min_TSS_cap_informative_reads or more informative reads capped. The guide's 5'
    # ends are those with TSS "True", or all of them for a gtf without the attribute (a
    # reference annotation). Acts only when the library is known to carry the signature
    # (TSS_cap_signature "on", set by the library calibration): with no signature
    # ("off") or too few peaks to tell ("auto" left in place) no site is rejected.
    # A model whose start is rejected stays, without a TSS claim.
    "require_cap_for_new_TSS": True,
    # With require_cap_for_new_TSS, a new TSS with fewer than
    # min_TSS_cap_informative_reads informative reads: "reject" (no cap evidence, no
    # TSS) or "keep" (called without being judged).
    "require_cap_low_info_TSS": "reject",
    #
    ## - cell-type aware TSS / PolyA site pruning (single-cell discovery)
    # Given a barcode -> cell cluster table (site_cell_clusters_tsv: tab-delimited
    # barcode, cluster; a header line is skipped), the support-fraction prunes
    # (min_TSS_iso_fraction, min_PolyA_iso_fraction) keep a site that fails on the
    # pooled reads but passes within some cell cluster. The cluster test counts the
    # FULL library bam (--bam, not the coverage-normalized splice-graph bam) at the
    # component's sites: per cluster, reads ending within each site's span and the
    # distinct cells among them, under the same read rules as the splice graph
    # (SiteClusters.count_exact). The cell barcode is the one LRAA puts in each read
    # name (barcode^umi^name). A site passes in a cluster with at least
    # min_alignments_define_{TSS,polyA}_site reads from at least
    # site_cell_clusters_min_cells cells, and a Wilson lower bound (z =
    # site_cell_clusters_min_confidence_z) of its share of the cluster's site reads in
    # the gene of at least the same fraction; that share must also be at least
    # site_cell_clusters_min_dshare above the site's share in the remaining clustered
    # cells, with the bounds separating (cluster lower > rest upper), as the intron
    # guarantee judges introns. The comparison with the rest and the cell floor stop
    # chance: with many clusters a site just under the fraction everywhere passes in
    # some cluster by sampling alone, and a few cells' reads are not independent
    # evidence (shuffled cell labels test both). A TSS kept this way must also carry the cap signature
    # (prune_uncapped_alt_TSS's test; none where the library shows no signature). A
    # PolyA site is considered only with site_cell_clusters_rescue_PolyA, and not with
    # more than site_cell_clusters_PolyA_max_downstream_A A's in the 10 genomic bases
    # 3' of it (an oligo-dT template: internal priming). Unclustered barcodes count
    # only in the pooled totals. Sites kept this way are named in the GTF
    # (TSS_cluster_kept / PolyA_cluster_kept: the clusters). Without a table the
    # prunes are unchanged.
    "site_cell_clusters_tsv": None,
    "site_cell_clusters_digest": None,  # set by LRAA from the table's content
    # a table whose barcodes match fewer than this fraction of the barcoded reads of a
    # contig strand with >= 1000 barcoded reads stops the run: the table and the bam
    # do not belong together, and the rule would silently do nothing
    "site_cell_clusters_min_matched_frac": 0.2,
    # log one SITE_CLUSTER_EVAL line per site the cell-type aware check looks at (tuning aid)
    "site_cell_clusters_eval_log": False,
    "site_cell_clusters_min_confidence_z": 3.09,  # one-sided, ~0.001
    "site_cell_clusters_min_cells": 5,
    # share in the cluster minus share in the remaining cells (as intron_cell_clusters_min_dpsi)
    "site_cell_clusters_min_dshare": 0.2,
    # on by default, like the TSS rescue; acts only when site_cell_clusters_tsv is given
    "site_cell_clusters_rescue_PolyA": True,
    "site_cell_clusters_PolyA_max_downstream_A": 5,  # of the 10 bases 3' of the site
    # Cell-type specific introns (with site_cell_clusters_tsv; CellTypeIntrons.py): after
    # the draft quant, an intron is flagged when some cell cluster uses it much more than
    # the remaining cells, as a PSI against the introns sharing its donor or acceptor:
    # >= intron_cell_clusters_min_reads reads from >= intron_cell_clusters_min_cells
    # cells in that cluster, PSI higher by >= intron_cell_clusters_min_dpsi, and Wilson
    # bounds (z = site_cell_clusters_min_confidence_z) that separate (cluster lower >
    # rest upper). After the isoform filters, the best pre-filter model carrying a
    # flagged intron is put back when the kept models leave its reads from the enriched
    # clusters unexplained (no kept model compatible): >= intron_cell_clusters_min_
    # carrier_reads such reads, and >= intron_cell_clusters_min_unexplained_frac of the
    # intron's reads from those clusters. Best = compatible with >= that many of them,
    # full length (TSS and PolyA) first, then the most such reads, then all reads.
    # Restored models are tagged cell_type_intron_kept.
    # The eval log (site_cell_clusters_eval_log) writes INTRON_CLUSTER_EVAL lines.
    # On by default; it acts only when site_cell_clusters_tsv is given.
    "intron_cell_clusters_guarantee": True,
    "intron_cell_clusters_min_reads": 5,
    "intron_cell_clusters_min_cells": 5,
    "intron_cell_clusters_min_dpsi": 0.2,
    "intron_cell_clusters_min_carrier_reads": 3,
    "intron_cell_clusters_min_unexplained_frac": 0.25,
    # 'unexplained' (above) or 'best_carrier': the best pre-filter carrier by unique
    # reads from the enriched clusters, then full length, comes back if filtered.
    "intron_cell_clusters_restore_rule": "unexplained",
    "min_new_TSS_capped_reads": 2,
    "protect_capped_alt_TSS": True,
    "TSS_cap_G_baseline": "auto",
    "min_TSS_cap_frac": 0.10,  # capped fraction of a site's informative reads
    "min_TSS_cap_informative_reads": 5,  # below this a site is not judged
    "min_TSS_cap_signal_delta": 0.10,  # peak minus non-peak capped fraction to enable
    "min_TSS_cap_calibration_reads": 200,  # non-peak informative reads to calibrate
    # The contrast is per peak: the upper quartile of peak capped fractions (peaks
    # with >= min_TSS_cap_calibration_peak_reads spliced informative reads, at least
    # min_TSS_cap_calibration_peaks of them; else all peak reads pooled). Pooled, one
    # deep uncapped truncation pile-up switched off a whole strand: FTD nuclei
    # chr10:10-20 Mb plus strand, VIM's downstream site, 13.1% vs 5.8% (v0.46.0).
    "min_TSS_cap_calibration_peak_reads": 10,
    "min_TSS_cap_calibration_peaks": 10,
    # "auto": decide per contig strand from the contrast above. "on": the library is
    # known to carry the signature; only the baseline is estimated, from as few as
    # min_TSS_cap_baseline_reads non-peak reads (or none, with TSS_cap_G_baseline
    # an int). "off": no cap rules. Since v0.47.0 the library-level calibration
    # below sets "on"/"off" and the baseline for every graph build; a cluster's reads
    # alone are often too few to calibrate (FTD chr19, the three smallest clusters:
    # off in 60-90% of builds at v0.46.0), and off calibration also lifts
    # require_cap_for_new_TSS, so a run over part of a library should be handed the
    # whole library's calibration (LRAA.wdl internal_cap_calibration_json).
    "TSS_cap_signature": "auto",
    "min_TSS_cap_baseline_reads": 20,
    # v0.47.0: decide once per LIBRARY instead (pylib/TSS_cap_calibration.py). A
    # discovery run with TSS_cap_signature "auto" first scans the bam, one worker per
    # contig, and pools every contig strand's peaks and off-peak starts into one
    # decision and baseline, which replace "auto" for every graph build and chunk
    # worker; the report is <output_prefix>.TSS_cap_calibration.json. False keeps
    # the per-graph decision above. LRAA-singlecell.wdl runs the scan once on the
    # full bam and hands the result to both discovery phases, so a cluster's runs
    # inherit the library's calibration.
    "TSS_cap_prepass": True,
    # The library decision reads the per-peak capped fractions, which are bimodal
    # with the signature (an uncapped mode near the transcript-body rate, a capped
    # mode at promoters) and one mode at 0 without it; see TSS_cap_calibration.decide.
    "TSS_cap_prepass_min_peak_reads": 20,  # informative spliced starts for a peak to count
    "TSS_cap_prepass_min_peaks": 50,  # fewer peaks judged: off
    "TSS_cap_prepass_min_capped_mode_frac": 0.10,  # MORF trimmed reads: 1.3% of peaks
    "TSS_cap_prepass_min_capped_mode_peaks": 50,
    "TSS_cap_prepass_min_mode_separation": 0.20,  # capped minus uncapped mode median
    #
    ####################
    ## polyA site config
    # ON for every platform as of v0.37.0. This is the switch the MCF7 evidence
    # in the TSS block above actually argues for -- see there for the numbers;
    # it must move together with strip_polyA_on_proximal_window below.
    "infer_PolyA": True,  # include PolyA site feature in read path assignments
    "max_dist_between_alt_polyA_sites": 50,
    "min_alignments_define_polyA_site": 5,
    "min_frac_alignments_define_polyA_site": 0.1,
    "min_PolyA_ident_length": 7,  # examine softclipped ends of reads, if have polyA with at least this number of bases at terminus, strip it and extended match out
    "min_PolyA_iso_fraction": 0.05,  # during initial TSS definition, require for a 'gene' that a TSS has at least this fraction of polyA-candidate gene reads assigned..
    "max_soft_clip_at_PolyA": 0,  # max amount of softclipping allowed at the end of an alignment to mark it as a candidate boundary
    "min_soft_clip_PolyA_base_frac_for_conversion": 0.8,  # if soft-clipped is at least this frac polyA evidence, then removing soft clipping and marking as candidate polyA read.
    #
    # The two keys above decide whether to STRIP a clip and move a boundary; the
    # two below decide whether a clip counts as EVIDENCE of a real 3' end, and
    # they are deliberately separate because the questions differ. Stripping is
    # scored over the whole clip, which is safe only when the clip is nothing but
    # tail. An ONT cDNA clip is tail + adapter + barcode, so that test fires on
    # 1.1% of reads at GENCODE 3' ends on SGNex MCF7 where scoring the 20 bases
    # nearest the alignment fires on 65.2%. Evidence is therefore read from the
    # proximal window.
    "polyA_tail_proximal_window": 20,  # bases of the clip nearest the alignment scored for tail evidence
    "min_proximal_tail_base_frac": 0.8,  # min A (fwd) / T (rev) fraction in that window to call an external tail
    #
    # Whether proximal tail evidence may also STRIP the clip, and not merely be
    # recorded. A read may only define a polyA site when its residual clip there
    # is <= max_soft_clip_at_PolyA (0 below), so a tail left in place silences
    # the read that carries the evidence.
    #
    # This is SUPPORT FOR RAW cDNA, not a defect in the behaviour above. The
    # whole-clip test is correct for the input LRAA has assumed: Pychopper and
    # Kinnex remove adapters and primers but leave the tail, so the clip IS the
    # tail and scoring all of it works. A raw ONT cDNA clip is tail + adapter +
    # barcode, and the same test then fires on 1.1% of reads. MEASURED on raw
    # MCF7: of 1,729 reads carrying a genuine proximal tail, 27 (1.6%) were
    # allowed to contribute to a polyA site. Enabling this takes eligibility
    # there from 1.1% to 50.7%.
    #
    # Unlike the evidence slot, this MOVES PolyA vertices, so it changes the
    # assembly and invalidates both the alignment and splice-graph caches.
    #
    # On by default, and inert on input that was already trimmed -- which is
    # what makes it safe to default: it only acts on clips the whole-clip test
    # misses, and only matters at all when polyA sites are being inferred.
    # Verified inert on
    # adapter-trimmed input -- on the pychopper-processed Sequins/SIRV benchmark
    # the two tests agree to within 20 reads in 20,000 and all five datasets
    # produce byte-identical GTFs in both modes. Also inert on Kinnex/Iso-Seq,
    # where 98.4% of reads carry a 3' clip shorter than min_PolyA_ident_length.
    # Where it does act -- untrimmed ONT with inference on -- it recovers 187
    # additional exactly-matching transcripts against GENCODE on SGNex MCF7
    # (+9.3%), for 1.8 points of precision.
    "strip_polyA_on_proximal_window": True,
    #
    # An untrimmed polyA tail can be ALIGNED rather than soft-clipped: minimap2
    # in splice mode will happily place it on a genomic A-run kilobases away,
    # behind a spurious terminal intron.  The soft-clip handling above never sees
    # those bases, because by then they are an exon.  Such an alignment reports a
    # 3' end in the wrong place and invents a junction, so the whole alignment is
    # discarded rather than repaired -- the transcript's remaining reads, which
    # terminate correctly, are what should define its boundary.
    "no_exclude_polyA_terminal_segment": False,
    "max_polyA_terminal_segment_length": 24,  # only a block this short can be a landed tail rather than an exon
    #
    ####################
    ## Terminal boundary definition
    "terminal_boundary_method": "percentile",  # choices: "extreme" (min/max), "mean", "median", "quartile" (Q1/Q3), "percentile" - method for defining terminal coords when TSS/PolyA not annotated
    "terminal_boundary_percentile": 90,  # when terminal_boundary_method is "percentile", use this percentile (e.g., 90 means 10th percentile for left, 90th for right)
    # Minimum read count required for mean/median/quartile/percentile adjustment; below this threshold, the existing boundary is retained
    # (the terminal exon's splice-graph edge, i.e. the longest extension), unless terminal_boundary_method_low_count says otherwise.
    "min_reads_for_terminal_adjustment": 7,
    # Rule for an unsupported end (no TSS / PolyA site) backed by 1 <= n < min_reads_for_terminal_adjustment reads ending in the
    # terminal exon: None keeps the exon edge (default); "median" places the end at the median read end, at both ends;
    # "median_5prime" does so only at the transcript's 5' end (strand-aware), and 3' ends keep the edge. Applies to the
    # mean/median/quartile/percentile methods; ends with >= min_reads reads follow terminal_boundary_method as before.
    "terminal_boundary_method_low_count": None,
    # Experiments on unsupported TSS ends only; PolyA ends do not read these. None = off.
    # terminal_boundary_percentile at the transcript's 5' end (80 = 20th percentile from the 5' side).
    "terminal_boundary_percentile_TSS": None,
    # Named rule for an unsupported TSS end: see LRAA.tss_end_by_rule. Default "own_vote" (v0.48.0): the read 5' end
    # pile-up (+-2 bp) among the reads the model represents, else among the reads of models sharing its first intron,
    # else their 20th percentile from the 5' side, at any read count (pile-up size: the two keys below).
    # MEASURED chr19 de novo, multi-exon 5' ends within a CAGE peak: BT474 76.5 -> 83.5%, HG002 67.1 -> 77.3%
    # (v0.48.0 defaults). None restores v0.47.0 (percentile, exon edge below min_reads).
    "terminal_TSS_end_rule": "own_vote",
    # own_vote at the TSS end, outside a merge: a winning read 5' end peak needs at least min_peak_reads reads
    # or min_peak_frac of the reads voting, whichever is fewer (never fewer than 2). None for both = 2 reads.
    # Against a chance 2-read peak far inside a well-read model (UHRR RTL6).
    "terminal_end_rule_own_vote_min_peak_reads": 3,
    "terminal_end_rule_own_vote_min_peak_frac": 0.20,
    # own_vote at the TSS end, outside a merge: when the model's own reads give no peak, the reads of every model
    # with the same first intron vote (same peak test) before the 20th percentile of own reads is taken. The 5'
    # reads of isoforms differing only downstream are the same evidence (SLC30A1: the capped TSS reads sat with
    # the short-3' sibling, the long-3' model's own 8 reads were mostly 5'-truncated).
    "terminal_end_rule_own_vote_shared_first_intron": True,
    # own_vote at the TSS end in three tiers (default on since v0.49.0). 1) a peak (own reads, then shared-first-intron reads,
    # same peak test as above) -> the peak; 2) no peak, >= tiered_min_reads own reads -> their 20th percentile from the
    # 5' side; 3) no peak, fewer -> the outermost own read 5' end (the longest read). Applies in a merge too (one end
    # per input model). NOTE: the 20th percentile of <= 5 reads already is the outermost read, so with 7 the tiers
    # change v0.48.0 only for models with exactly 6 own reads and no peak.
    "terminal_end_rule_own_vote_tiered": True,
    "terminal_end_rule_own_vote_tiered_min_reads": 7,
    # With the tiered rule, ref-guided: the annotated 5' end of a reference transcript with the model's own intron
    # chain is a candidate in tier 3 (the outermost of it and the own reads wins). It is not a read: it does not count
    # toward tiered_min_reads and never votes or enters the percentile.
    "terminal_end_rule_own_vote_tiered_reference_end": True,
    # The same named rules applied to the PolyA end, mirrored ("own_vote" = peak of own reads, else 20% from the 3' side).
    "terminal_PolyA_end_rule": None,
    # With a rule above: own reads ending beyond the terminal exon count too, and the end may extend past the exon edge.
    # An extended end that leaves the model without a spacer-free path in the splice graph is not applied
    # (the remap after the adjustment would otherwise drop the model); the un-extended rule end is used instead.
    "terminal_end_rule_extend": True,
    # With terminal_end_rule_extend: an end more than this many bp past the exon edge needs >= 2 read ends within +-2 bp;
    # otherwise the un-extended rule end is used. None = no limit. 200 MEASURED HG002 chr19: 5' CAGE 75.4 -> 75.7%,
    # fewer ends moved by lone reads. Not applied in a merge (one end per input model is the evidence there).
    "terminal_end_rule_extend_unvoted_max": 200,
    # Merge only: the merged model's unsupported ends get the same adjustment as a normal model's, with
    # one read end per input model as the evidence (LRAA.own_chain_source_model_ends): the rules above where
    # set, else terminal_boundary_method (exon edge below min_reads_for_terminal_adjustment input models).
    "merge_end_rule_from_sources": True,
    # Merge only: with merge_trim_to_boundary_full_alt_site_window, measure the distance to a TSS / PolyA node
    # from the model's own end, not from the outer edge of the graph node that end falls in.
    "merge_trim_from_model_end": True,
    # Merge only: re-path and snap the reconstructed models once before their ends are adjusted, so an end
    # about to land on a TSS / PolyA node already counts as carrying that call.
    "merge_repath_before_end_adjustment": True,
    # Merge only: an end adjustment that would carry an end past a TSS (5' end) or PolyA (3' end) site in the
    # graph stops on the first such site instead.
    "merge_end_stop_at_called_site": True,
    # Merge only: after the final re-path, models with identical exons (ends adjusted onto the same site) become one.
    "merge_dedupe_identical_models": True,
    # Merge only: an end on a TSS / PolyA site counts only if an input model of the merged model ends within
    # max_dist_between_alt_{TSS,polyA}_sites of that site. Otherwise the site node comes off the path, the flag
    # goes and the end gets the normal adjustment; merge_end_stop_at_called_site stops only on sites that pass.
    # Implies the re-path of merge_repath_before_end_adjustment.
    "merge_site_end_requires_source_support": True,
    # Merge only: after reconstruction, absorb a merged model with no TSS node into the model of its gene
    # that contains it: its path inside the container's with no PolyA node or the container's, or (inputs
    # from different clusters end a few bases apart) the container minus its 5'-most introns with a 3' end
    # within max_dist_between_alt_polyA_sites of the container's. The 5' truncation cases of
    # prune_likely_degradation_products, which each per-cluster run applies; a cluster lacking the
    # container keeps the truncation otherwise. False = the merge prunes nothing.
    "merge_prune_degradation_products": True,
    #
    # compatible and contained isoform filtering
    "max_rel_frac_expr_alt_compat_contained": 0.2,  # if iso-j contained by iso-i has < this frac of their combined expression, iso-j gets pruned
    # A contained model's terminal feature stops protecting it from absorption
    # once that feature holds this fraction or less of the strongest feature of
    # the same type in its gene. Consulted only by the containment decision in
    # TranscriptFiltering.prune_likely_degradation_products; the site itself is
    # never deleted, it just no longer confers immunity.
    #
    # 0.20 mirrors max_frac_alt_TSS_from_degradation, which asks the same question
    # of the same kind of evidence. MEASURED on five Arena ONT datasets: polyA
    # sites that appear only once infer_PolyA is on hold a median 0.06-0.14 of the
    # gene's strongest site, against exactly 1.000 at annotated 3' ends. The
    # expression test this sits in front of separates those two classes not at all
    # (median 0.350 vs 0.349 on LSK109). Set 0 to require exact feature identity,
    # which is the prior behaviour.
    "max_frac_alt_terminal_feature_absorbable": 0.20,
    #
    ## read assignment to transcript criteria
    "fraction_read_align_overlap": 0.75,  # min fraction of read length that must overlap the compatible transcript isoform structure
    #
    # misc settings
    "min_path_score": 1,  # min number of reads required for reporting isoform
    #
    # transcript filtering criteria
    "min_transcript_length": 200,
    "min_isoform_fraction": 0.01,
    "min_frac_gene_unique_reads": 0.01,  # minimum fraction of all uniquely assigned reads per gene
    #########################################################################
    # Whole-genome alignment-mismapping filter (v0.40.0). A POST-MERGE stage --
    # it runs once on the merged genome-wide gtf + quant.expr, never per chunk --
    # that removes isoforms which are alignment/strand-mismapping artifacts of a
    # much-higher-expressed transcript. Two independent detectors, unioned:
    #   (1) MIRROR (coordinate): a multi-exon model on the opposite strand to a
    #       higher-expressed model, with high exonic base overlap and every splice
    #       site within mismap_junction_tolerance bp of that model's exon
    #       boundaries. Catches wrong-strand ("s") near-mirrors and needs no genome.
    #   (2) SEQUENCE (minimap2 cDNA all-vs-all): a model whose spliced cDNA is
    #       >= mismap_min_seq_identity%% identical over >= mismap_min_seq_coverage of
    #       its length to a DIFFERENT-gene, higher-expressed model. Catches run-ons
    #       ("x"), chimeras, and same-strand mismappings.
    # Both gate on mismap_max_expr_fraction: only removed when the model carries
    # < that fraction of the matched model's expression. That low-expression gate
    # is what makes it safe (well-expressed paralogs are retained) and lets the
    # quant be repaired by dropping the rows and renormalizing TPM rather than
    # requantifying. The cross-gene requirement (sequence detector) keeps genuine
    # minor same-gene isoforms. Requires the genome fasta (for cDNA extraction).
    "filter_mismappings": True,  # master switch; --no_filter_mismappings sets False
    "mismap_min_seq_identity": 99.0,  # percent identity of the cDNA-vs-cDNA match
    "mismap_min_seq_coverage": 0.85,  # fraction of the query cDNA the match must cover
    "mismap_max_expr_fraction": 0.01,  # remove only if expr < this fraction of the match's expr
    "mismap_junction_tolerance": 20,  # bp tolerance, mirror splice site vs opp-strand exon boundary
    "mismap_min_base_overlap": 0.5,  # mirror: min exonic base overlap fraction with the opp-strand model
    # Also correct the read tracking (and the gene-body sidecar) when the filter removes
    # isoforms: their rows are dropped, reads they shared are re-split over the read's
    # surviving isoforms (same total), reads with only removed isoforms become
    # unassigned, and quant.expr is recomputed from the corrected tracking for the
    # affected genes. Keeps gtf, quant.expr, tracking and the single-cell matrices built
    # from the tracking in agreement (pylib/MismapTrackingResplit.py).
    "mismap_resplit_tracking": True,
    # No model survives assembly/discovery filtering that quantification could not put a
    # whole read on. A COUNT of assigned reads, applied to every model -- novel and
    # reference-containing, monoexonic and spliced -- before any other filter runs, and
    # again after the isoform-fraction EM moves the counts.
    #
    # Scoped to filtering, not to the reported number. The final quant that follows can
    # still put an all_reads below this, and is deliberately not gated: see the NOTE
    # beside it in LRAA. Quant-only does not apply it either -- a quantification answers
    # about every transcript it was asked about.
    #
    # The thresholds below it are all relative -- TPM against library depth, isoform
    # fraction against the gene, cells against the roster -- so each of them can be
    # cleared by a model holding a hundredth of a read in a quiet neighbourhood. This is
    # the one absolute floor, and it is in the unit the question is actually asked in:
    # "did a read support this". Fractional because EM assignments are fractional, and a
    # total rather than a unique count because an isoform indistinguishable from its
    # neighbours over every individual read still earns its row once a read's worth of
    # mass lands on it.
    #
    # 0 disables it and restores the previous behaviour, where any nonzero EM mass was
    # enough for a multi-exonic model.
    "min_reads_retain_isoform": 1.0,
    "min_monoexonic_TPM": 1.0,
    # Require a single-exon model to show some evidence of a real 3' end. A
    # multi-exonic model is vouched for by its intron chain; a monoexonic one has
    # nothing structural, so we ask whether anything marks where it ends: an inferred
    # PolyA site, or a genomic PAS hexamer upstream of the terminus. A polyA tail in the
    # reads does not count (TranscriptFiltering.filter_monoexonic_isoforms_by_terminal_
    # evidence has the measurements).
    #
    # This replaces require_terminal_feature_for_monoexonic, which demanded an inferred
    # TSS or PolyA and so measured whether inference succeeded in that run rather than
    # whether a model is real: it deleted 99.98% of monoexonic models on A549 ONT and
    # 55% of all output on MCF7, while 88.7% of HiFi models clear it.
    #
    # MUST be declared here, not merely read with config.get(): --config_update
    # drops keys absent from this dict ("ignoring unknown config key"), so an
    # undeclared key is silently a no-op in every chunked run.
    "require_terminal_evidence_for_monoexonic": True,
    # A multi-exonic model is kept only if quantification gave it expression above this
    # value. The default of 0 means "any expression at all": supplied models are
    # selectable from the trellis on their synthetic template read, and this decides
    # whether they were actually expressed. Raise it to demand more than a trace; set it
    # negative to disable the check and report every selected multi-exonic model.
    #
    # This is NOT the reference reprieve and no longer matches it. retain_expressed asks
    # for min_reads_retain_reference (a whole assigned read); this asks only for nonzero
    # mass, and it applies to novel and reference-containing models alike.
    "min_multiexonic_TPM": 0.0,
    # A monoexonic model has no intron chain to corroborate it, so its only structural
    # evidence is that its reads describe one contiguous thing. Reads that tile a long
    # span without overlapping each other describe a covered region, not a transcript:
    # 500bp reads can never establish a 20kb unspliced isoform. This is the fraction of
    # a model's supporting reads that must mutually overlap at some single base
    # (i.e. peak read depth / supporting read count). Self-calibrating: long reads and
    # genuinely stacked support pass regardless of model length. 0 disables the check.
    "min_monoexonic_read_span_peak_frac": 0.5,
    # Minimum ratio of a monoexonic model's coverage-depth ("adjusted") TPM to its
    # read-count TPM. Equivalently, the mean fraction of the model an individual
    # supporting read covers. Reads that each span the model give a ratio near 1;
    # reads that tile it drive the ratio toward 1/read_count. Scale-free, so it
    # measures agreement rather than abundance. 0 disables the check.
    "min_monoexonic_adjusted_TPM_ratio": 0.20,
    # Single-cell only. Minimum number of distinct cells that must contribute a read
    # to a NOVEL monoexonic model. Monoexonic models containing a reference model are
    # exempt via reference_model_reprieved(), so the exemption is conditional on
    # min_reads_retain_reference and is not categorical; bulk input carries no barcode
    # in its read names so the check self-disables there. An absolute count
    # rather than a fraction of the cluster: measured across 14 PBMC clusters (122 to
    # 1,506 cells), a fraction's stringency swung with roster size, while recovery of
    # reference-matching monoexons against an absolute bar was stable -- 98% at 3
    # cells, 92% at 5, 73% at 10. 0 disables.
    "min_monoexonic_supporting_cells": 5,
    # Internal priming is rejected during PolyA site identification
    "filter_internal_priming": True,
    "restrict_internal_priming_filter_to_monoexonic": True,
    # Util_funcs.looks_internally_primed also fires on the PolyASite atlas's own rule:
    # >= 7 A's or an A-hexamer in the 10 bases downstream of the 3' end (in transcript
    # sense), besides >= 12 of 20 or an A-hexamer in the first 8. Added 2026-12-25: read
    # ends from unspliced 3' fragments (ME_graph_sites_count_compatible_unspliced_reads)
    # brought many A-rich sites that passed the older rule and are absent from the atlas.
    "internal_priming_polyASite_rule": True,
    # When True, a monoexonic transcript that looks internally primed is retained if its
    # 3' end agrees with a reference annotation 3' end -- proximity to a known_transcripts
    # terminus, not to any measured cleavage atlas. Inert without a reference.
    "spare_monoexonic_internal_priming_with_known_3prime": True,
    # Where the internal-priming veto DELETES a read-derived PolyA candidate during
    # site identification (Splice_graph._incorporate_PolyA_objects), rather than letting
    # it through to be judged later at transcript filtering.
    #
    #   "always"       -- DEFAULT (and the behaviour up to v0.34.0). Delete in every graph.
    #   "spliced_only" -- the default from v0.35.0 to v0.54.0. Delete in the ME (spliced) graph, KEEP in the SE
    #                     (monoexonic) graph built separately by build_SE_transcripts.
    #   "never"        -- keep everywhere. NOT recommended: it rewrites the ME graph
    #                     too, spawning competing spliced 3'-variants. Measured on
    #                     chr22 it triples FSM reference loss (46 vs 15) and inflates
    #                     ISM 12%, for roughly twice the monoexonic reduction.
    #
    # Deleting the site removes a terminus the graph needs: no path can END there, so
    # every model over the locus runs on to the next available 3' vertex. Measured at
    # DGCR2 (chr22:19.117-19.120 Mb, two +-strand monoexonic coverage peaks antisense to
    # the gene): all 21 +-strand candidates were rejected, and the models built then
    # spanned BOTH peaks -- 19,117,546-19,119,735 -- across a valley where coverage falls
    # from ~280 to ~22. The left peak was not absent from the output, it was absorbed
    # into an over-long neighbour.
    #
    # The same placement error costs annotated 3' ends: spare_polyA_veto_at_known_3prime
    # below can only spare a candidate that EXISTS, so deleting it first makes that
    # reprieve unreachable.
    #
    # "spliced_only" exists because keeping the site everywhere has a measured cost on
    # SPLICED models, which is where this rule was never needed: the terminus only has
    # to exist for monoexonic reconstruction. On chr22, "never" moved se_antisense
    # 100 -> 24 but also lost 46 FSM reference isoforms and raised ISM 12% -- the
    # absorbing-vertex truncation the rejection site warns about. The SE graph is built
    # separately (build_SE_transcripts -> Splice_graph(restrict_splice_type="SE")), so
    # the deferral can be confined to it and the spliced graph left untouched.
    #
    # Judgement is deferred to TranscriptFiltering.filter_internally_primed_transcripts,
    # which annotates every emitted 3' terminus and deletes primed monoexonic models.
    #
    # Affects graph construction, hence registered in _SPLICE_GRAPH_CONFIG_KEYS.
    # Measured "spliced_only" vs "always": se_antisense 124 -> 59 (chr20) and
    # 100 -> 51 (chr22); ALL spliced output unchanged to the model on chr22
    # (4,252 both ways), ISM +1%, 8-15 FSM reference isoforms lost of ~1,500.
    #
    # "always" is the default since v0.99.0. A single-exon isoform no longer has to end at
    # a site to be bounded (SE_model_trim_min_depth_frac), and one with a called TSS is
    # kept wherever its reads end, so the primed sites are not needed as termini; kept,
    # they cut MALAT1 and NEAT1 into pieces that were then all deleted.
    "reject_internally_primed_polyA_sites": "always",
    # ---- Single-exon (SE) graph and models (SEGraphRules.py) ----
    # Unspliced reads over spliced isoforms' exons stay out of the SE graph
    # (min_SE_read_ME_exon_overlap_pct) unless the unspliced depth over the read exceeds
    # this many times the spliced depth; a read contained in one spliced exon still
    # stays out, except from a strong capped start. The same ratio decides which spliced
    # models are too weak to count against a single-exon one. None: no exemption.
    "SE_graph_min_depth_ratio_over_spliced": 5,
    # Drop an SE-graph polyA site where fewer than this share of the reads reaching it end.
    "SE_graph_min_polyA_read_share": 0.1,
    # A primed site kept for its polyA signal must also have polyA_IP_veto_spare_PAS_
    # min_dominance times the reads of any polyA site of a spliced isoform over it.
    "SE_graph_primed_polyA_vs_spliced_sites": True,
    # Build SE isoforms only from reads assigned a TSS or a polyA site.
    "SE_graph_require_end_on_path": True,
    # What a novel single-exon model must show (SEGraphRules.filter_by_end_evidence).
    "SE_model_require_end_evidence": True,
    "SE_model_min_share_ending": 0.5,
    "SE_model_min_cap_frac_TSS_only": 0.4,
    # Where the 3' end looks internally primed and was kept for its polyA signal and
    # dominance, also require a TSS or, in a run with annotation, overlap with an annotated
    # exon on the same strand: many annotated 3' ends look primed, and the reads of a
    # single-exon isoform often don't reach its start.
    "SE_model_primed_end_requires_TSS": True,
    "SE_model_annotated_exon_spares_primed_end": True,
    # A called TSS is enough for require_terminal_evidence_for_monoexonic, and exempts a
    # single-exon model from deletion for an internally primed 3' end.
    "SE_model_TSS_is_end_evidence": True,
    # A model with a TSS and a polyA site skips the read-stacking filters
    # (min_monoexonic_read_span_peak_frac, min_monoexonic_adjusted_TPM_ratio).
    "SE_model_both_ends_skip_shape_filters": True,
    # A model with one called end is cut where its reads' depth, walking from that end,
    # falls below this fraction of its peak. None: not cut.
    "SE_model_trim_min_depth_frac": 0.05,
    # A single-exon model with a polyA site and no called TSS starts at the 5' end of the
    # longest read ending at the site (reached by at least the fraction above of the reads
    # ending there), so one read runs its whole length, and not at the most common read
    # start (terminal_end_rule). Its reads share an end, so min_monoexonic_adjusted_TPM_ratio,
    # which looks for reads tiling a model, is skipped.
    "SE_model_open_start_from_longest_read": True,
    # Whether the ME (spliced) graph may emit SINGLE-EXON models.
    #
    # The ME graph is fed only reads with an intron in their CIGAR
    # (Pretty_alignment_manager partitions on has_introns()), but that is a GLOBAL
    # property of the alignment. A read whose junction lies far outside a given window,
    # or whose junction the graph rejected for lack of support, contributes only exonic
    # blocks locally. Where such blocks accumulate with no validated junction at their
    # boundaries, the ME graph grows an ISOLATED exon segment and path enumeration can
    # only emit it as a single-exon model.
    #
    # Measured at chr20:35,674,748-35,676,911 (antisense to NFS1): the ME graph held one
    # exon segment E:4928[+] with no incident intron -- nearest + introns 43 kb upstream
    # and 15 kb downstream -- built from 47 spliced reads of which 42 had every intron
    # outside the window. It emitted a 2,163 bp single-exon model that overran a 147-read
    # internally primed 3' stack by 153 nt and swallowed a second 63-read primed site.
    # 19 of 181 ME models (10%) in that region were single-exon.
    #
    # Those models are also load-bearing downstream: ME_transcripts becomes the
    # SE_read_encapsulation_mask (LRAA), so an ME single-exon model masks the very
    # monoexonic reads the SE graph would otherwise have used to place the terminus
    # correctly. That makes the defect self-reinforcing.
    #
    # DEFAULT False: single-exon reconstruction is routed to the SE graph alone, which
    # is the graph that has the monoexonic reads, the monoexonic filters, and -- under
    # reject_internally_primed_polyA_sites="spliced_only" -- the retained PolyA termini.
    # Reference single-exon transcripts are unaffected: the ME builder is handed only the
    # intron-bearing reference subset, so it never carries them.
    #
    # Measured on chr20 on top of "spliced_only": se_antisense 59 -> 40, with FSM
    # reference loss essentially unchanged (8 -> 9 of ~1,500). At the NFS1 locus it is
    # what lets the SE graph see the reads at all and place termini on the two primed
    # sites instead of one model spanning both peaks.
    "ME_graph_emits_monoexonic_models": False,
    # Subtract the intronic coverage floor before the SE graph is segmented.
    #
    # Monoexonic coverage inside introns has a substantial near-uniform floor: measured
    # on PBMC chr20/chr22, 491k/465k monoexonic reads lie wholly outside annotated
    # exons, ~2 reads deep at the median intronic base. Segmenting that directly fuses
    # neighbouring real features into one smeared exon segment, which is where loose
    # single-exon boundaries come from -- measured 20-24% of a surviving monoexonic
    # model's span sits at or below its own host intron's background.
    #
    # SE graph only; the ME graph is untouched. Only bases intronic in the ME transcript
    # set and exonic in none of them are eligible, so nothing the spliced graph called an
    # exon is decremented. Measured with that protection: 33-35% of covered intronic
    # bases fall below the floor, 0 protected exonic bases touched, and coverage islands
    # RISE (3,450 -> 4,436 on chr20, ~1,100-1,400 splits per contig) as smears resolve
    # into separate features. Model counts are not the target and barely move: the
    # antisense monoexons sit 25-54x above their local background.
    #
    # ON BY DEFAULT. Measured cost, chr20, applied on top of spliced_only +
    # ME-monoexonic suppression: novel monoexonic 170 -> 148, se_genic 50 -> 30,
    # se_intergenic 1 -> 0, and 15 FSM reference isoforms lost against 22 gained. The
    # FSM movement is NOT caused in the spliced graph -- __ME_isoforms.gtf is
    # byte-identical with and without this setting (verified md5 6c0505c02b1e at
    # chr20:19.95-20.10 Mb). It arises downstream, where ME and SE models are combined
    # (LRAA) and quantified together: nine fewer SE models shift gene denominators and
    # EM mass, and the threshold filters that run next -- the absolute 1.0-read floor,
    # the weakest-first isoform-fraction filter, the degradation pruner -- are
    # order-sensitive and grant no reference reprieve, so marginal multi-exon models
    # flip. The models lost sit at median isoform fraction 0.031 against 0.061 overall.
    #
    # It removes whole low-coverage models more than it tightens boundaries: of 187
    # matched monoexonic models only 12 shortened (median 236 bp) and 174 were
    # unchanged, because a model peaking 25-54x above its local background does not
    # move its edges when 2 reads are subtracted.
    #
    # Affects graph construction, hence registered in _SPLICE_GRAPH_CONFIG_KEYS.
    "SE_subtract_intronic_background": True,
    # Intron-length percentile above which the subtraction is skipped. Long introns are
    # heterogeneous enough that a single median describes them poorly, and they hold most
    # intronic sequence but few of the fusions this addresses: p80 is 9,720 bp on chr20
    # and 7,558 bp on chr22, covering 80% of introns but only 22% of intronic bp.
    # Computed per contig-strand from the ME transcripts actually present.
    "SE_intronic_background_intron_length_pctile": 80,
    # Weak-junction guards for the SE pass (TUSCO single-exon genes reported only as a
    # spliced model: RNF26, SEPHS2, C6orf47, NCBP2AS2 in BT474, ~1,000 unspliced
    # full-length reads against a 2-read GT-AG junction). The ME models arrive at the SE
    # pass carrying each junction's spliced-read count J (build_ME_transcripts).
    #   SE_mask_max_readthrough_to_junction_ratio: an ME exon flanking an intron whose
    #     unspliced read-through T (reads spanning the whole intron) exceeds ratio x J
    #     does not mask unspliced reads (min_SE_read_ME_exon_overlap_pct).
    #   SE_intronic_background_max_floor_to_junction_ratio: an intron whose background
    #     floor (median intronic coverage) exceeds ratio x J is not subtracted.
    # None disables a guard (v0.47.0 behaviour). Default 20, measured on BT474 chr19
    # (docs/SE_weak_junction_guard.md): 13 of 11,257 model introns have T/J > 20, none
    # of them a GENCODE intron (the highest annotated intron sits at T/J 9.3, FOSB's
    # retained introns at 3-3.5); the TUSCO failures sit at T/J 61-608. The floor guard
    # skips 5 of 7,948 eligible introns there. Both are needed: the mask guard alone
    # leaves the unmasked read-through pile to be subtracted as "background", and the
    # subtraction guard alone cannot help where the mask removed every unspliced read.
    "SE_mask_max_readthrough_to_junction_ratio": 20,
    "SE_intronic_background_max_floor_to_junction_ratio": 20,
    # Development aid: append per-intron (J, T, floor) rows to this path. None: off.
    "SE_weak_junction_stats_path": None,
    # Internal-priming veto at PolyA site identification: when a READ-DERIVED candidate
    # sits at a 3' end the supplied reference annotation also calls, the reference is
    # independent evidence that cleavage happens there, so the A-rich context veto is
    # waived.  Inert without a reference -- ref-free runs have no known 3' ends -- so
    # this only ever loosens a ref-guided run.
    #
    # "Also calls" means within max_dist_between_alt_polyA_sites / 2 (25 nt), not an
    # exact coordinate match: the candidate coordinate is the most-supported read end in
    # a 50 nt aggregation window, so it is not base-precise the way the annotation is,
    # and this is the window the transcript-level reprieve
    # (spare_monoexonic_internal_priming_with_known_3prime, and the multi-exonic rule
    # above it in TranscriptFiltering) already uses for the same question.  Measured
    # exposure on chr20: of 3,138,689 positions both strands where the veto would fire,
    # an exact match waives 193 and +/-25 waives 7,644.
    #
    # Affects graph construction, hence registered in _SPLICE_GRAPH_CONFIG_KEYS.
    "spare_polyA_veto_at_known_3prime": True,
    # File of TRUSTED cleavage 3' ends whose proximity waives the internal-priming
    # veto (--polyA_known; BED or GTF). When set, it REPLACES the reference-annotation
    # 3' ends as the endorsement source for spare_polyA_veto_at_known_3prime. None =>
    # fall back to the --gtf reference termini, EXCLUDING any flagged InternalPriming.
    # The exclusion is what stops a de-novo guide (an LRAA GTF from an earlier run)
    # from endorsing its own A-rich internal-priming termini and re-blessing them as
    # PolyA sites -- a single de-novo run vetoes them, but a guided run keyed on the
    # init GTF's transcript ends would otherwise spare them "on reference agreement".
    # Point it at the init phase's *PolyA bed* (already veto-filtered) for scg runs, or
    # at a curated atlas (e.g. PolyASite 2.0, converted to matching contig naming).
    # Affects graph construction, hence registered in _SPLICE_GRAPH_CONFIG_KEYS.
    "polyA_known": None,
    # Internal-priming veto at PolyA site identification: a READ-DERIVED candidate that
    # looks internally primed is spared when a polyadenylation signal (polyA_signal_motifs
    # within polyA_signal_window, as annotated on the output) sits upstream AND the site
    # turns out to be the dominant 3' end of its gene. The site is kept provisionally at
    # identification; once the graph components are known
    # (Splice_graph._resolve_PAS_provisional_PolyA, before the min_PolyA_iso_fraction
    # pruning) it stays only if it has the most read support of any PolyA site in its
    # component and at least polyA_IP_veto_spare_PAS_min_dominance times the support of
    # the best site that was not spared this way. Otherwise the veto applies after all.
    #
    # Why: a highly expressed gene whose real, PAS-backed 3' end sits in A-rich sequence
    # had that end vetoed, so its dominant isoform was replaced by a rare read-through
    # form ending at the next acceptable site downstream. The PAS alone is too weak a
    # signal to spare every A-rich site -- AATAAA/ATTAAA turn up by chance upstream of
    # many internal-priming stacks inside genes -- so the dominance condition keeps the
    # exemption to the gene's main end, where internal priming cannot be the explanation
    # for most of the gene's reads.
    #
    # Precedence: the reference reprieve (spare_polyA_veto_at_known_3prime) is checked
    # first, and in a graph where the veto is deferred
    # (reject_internally_primed_polyA_sites = "spliced_only", SE graph) the site is kept
    # as before and nothing is provisional. Sites from a reference or merge input
    # (from_reads=False) are never vetoed and so never affected. False: the veto deletes
    # every A-rich read-derived candidate the reference does not endorse.
    #
    # Affects graph construction, hence registered in _SPLICE_GRAPH_CONFIG_KEYS.
    "polyA_IP_veto_spare_PAS_dominant": True,
    # Minimum ratio of a PAS-spared site's read support to that of the best PolyA site of
    # its component that was not PAS-spared (0: being the component's top site is enough).
    "polyA_IP_veto_spare_PAS_min_dominance": 5,
    "ref_trans_filter_mode": "retain_expressed",  # choices ["retain_expressed", "retain_filtered"]
    # What retain_expressed demands of a reference-containing model before it is
    # exempted from the discovery filters. A COUNT of assigned reads, not a rate:
    # the reprieve previously asked get_TPM() > 0, which is
    # read_counts_assigned / num_total_reads and so fires on any nonzero EM mass at
    # all. On a 52M-read PBMC library that admitted 14,193 multi-exon reference
    # chains whose entire assigned mass was below 0.05 of one read -- 99% of them
    # carried some fractional assignment, none carried a read. write_expr prints
    # all_reads at one decimal, so they surfaced as "0.0" and read as unsupported
    # models being reported on the strength of their annotation.
    #
    # 1.0 means "the reads assigned to this structure sum to at least one read".
    # Deliberately not a UNIQUE read: an isoform indistinguishable from its
    # neighbours over every read still earns its output row once a full read's worth
    # of mass lands on it. Fractional because EM assignments are fractional; set 0
    # to restore the any-nonzero-mass behaviour.
    "min_reads_retain_reference": 1.0,
    # Reference reprieve of SPLICED models in the isoform-fraction filter, keyed on the
    # reference SPLICE PATTERN rather than on path containment. A model is kept there when
    # (a) its intron chain is a reference chain (has_novel_splice_pattern() is False,
    # wherever its ends sit), (b) it is the last standing model of its gene with that chain
    # (filtering runs weakest-first, so terminal variants go first), and (c) at least
    # ref_splice_pattern_reprieve_min_FSM_reads reads of the FULL bam carry exactly that
    # chain (ReferenceSupport.assign_ref_FSM_reads: quant's read filters and intron
    # convention; reads that also fit other isoforms count; depth normalization does not
    # apply). Containment still reprieves spliced models at the min-length filter, which
    # runs before the known/novel call. Output GTFs carry splice_hash and
    # ref_splice_pattern on multi-exon models, and ref_FSM_reads on reference-chain ones.
    # A guide GTF written by LRAA (column 2 "LRAA") contributes as reference chains only
    # its rows flagged ref_splice_pattern "True", and supplies their ref_FSM_reads, so a
    # run over part of a library guided by the whole library's GTF decides on the whole
    # library's counts; the merge carries the flag and the maximum count. WHY: the v0.48.0 5' end rule moves annotated
    # 5' ends, which broke path containment and dropped read-supported reference chains in
    # sc ref-guided runs; a chain no read carries is not kept on the annotation's word
    # alone. False restores the v0.49.0 containment reprieve and writes none of the
    # attributes.
    "ref_splice_pattern_reprieve": True,
    "ref_splice_pattern_reprieve_min_FSM_reads": 1,
    # Single-exon models are reprieved (min-length filter, monoexonic filters,
    # isoform-fraction filter) only when ref_supported -- same-strand reciprocal overlap >=
    # ref_supported_monoexonic_min_reciprocal_overlap with a reference single-exon
    # transcript -- instead of when they contain any guide model. Overlap with an exon of a
    # multi-exon reference does not count. Output GTFs carry ref_supported on single-exon
    # models; an LRAA guide row counts as a reference single-exon transcript only when
    # flagged ref_supported "True". 0.8 keeps the near-identical models and those with one
    # end offset by up to a few hundred bp (v0.49.0 PBMC / ALS single-exon models vs
    # GENCODE: no valley in the overlap distribution; 0.7 vs 0.9 moves ~200 models).
    "ref_supported_monoexonic": True,
    "ref_supported_monoexonic_min_reciprocal_overlap": 0.8,
    # An LRAA-produced guide (column 2 "LRAA") whose rows lack ref_splice_pattern
    # (multi-exon) or ref_supported (single-exon) cannot say which of its models stand for
    # reference transcripts, and discovery runs and the merge refuse it. True treats every
    # such row as a reference (the pre-v0.50.0 behaviour for those rows).
    "allow_unflagged_LRAA_guide": False,
    "min_reads_novel_isoform": 2,
    "min_unique_reads_novel_isoform": 2,
    "min_isoform_count_aggressive_filtering_iso_fraction": 10,  # allow for filtering mult isoforms in a single round if more than this number of isoform candidates.
    # Reads matching an isoform's intron chain exactly -- a full splice match --
    # are direct evidence for that whole structure. Where a splice pattern has at
    # least this many, the last isoform carrying it is kept rather than filtered
    # on isoform fraction or unique-read fraction.
    #
    # Both of those are relative to the gene, so a minor isoform of a deeply
    # sequenced gene must clear a bar that rises with the gene's expression: at
    # 3,324 gene reads the 1% unique-read floor asks for 33, and an annotated
    # SEC11A isoform with 21 reads carrying its exact chain was dropped for having
    # 0.63%. This is an absolute count so that direct evidence of a structure
    # cannot be outvoted by the depth of its neighbours.
    #
    # Only the last carrier is spared, so terminal variants of one chain do not
    # all survive on the strength of the reads they share. 0 disables.
    "min_FSM_reads_retain_isoform": 5,
    # Conditions on that exemption. The chain's FSM reads must also make up at least
    # this fraction of the gene's reads, since recurrent errors grow with depth...
    "min_FSM_frac_retain_isoform": 0.0005,
    # ...and the chain must not be a contiguous part of another standing isoform's
    # chain: a truncated read matches such a fragment exactly, so FSM reads say
    # nothing about whether it is real.
    "FSM_retain_excludes_ISM": True,
    # The same idea where low-frequency introns are pruned from the splice graph
    # (min_alt_splice_freq), so that the isoforms above get built at all: an intron
    # with at least this many reads and this fraction of the dominant intron's is
    # kept. Near-adjacent boundary aggregation still applies. Discovery only: a
    # quant-only graph keeps the introns of its models whatever their support.
    # 0 disables.
    "min_reads_retain_alt_intron": 5,
    "min_frac_retain_alt_intron": 0.0005,
    # True: those reads must share one intron chain, as the FSM reads of an isoform do,
    # so a junction seen in many differently spliced reads does not qualify on their sum.
    "retain_alt_intron_requires_shared_chain": False,
    # A novel spliced isoform (its intron chain matches no reference chain; in de novo
    # runs every spliced isoform) needs at least this many reads whose intron chain is
    # exactly its own (full splice match) to be reported. Applied in the isoform-fraction
    # filter, after the reference and min_FSM_reads_retain_isoform exemptions.
    # Single-exon isoforms are not affected. 0 disables.
    "min_FSM_reads_novel_isoform": 2,
    # ... unless dropping it would strand most of the gene's reads, 5' truncated reads of a
    # long mRNA with no other isoform to go to: it is kept when at least this fraction of
    # the gene's reads, and at least this many, are assigned to it alone. 0 disables.
    "min_frac_gene_reads_spare_novel_isoform": 0.5,
    "min_reads_spare_novel_isoform": 10,
    # Junction quality (isoform discovery only). A read is clean at a junction when its
    # alignment has no mismatched, inserted or deleted base within junction_clean_window
    # reference nt of either splice site (JunctionQuality.py; the idea of ESPRESSO's
    # perfectly aligned reads, Gao et al. 2023 Sci Adv, doi:10.1126/sciadv.abq5072).
    # An intron with fewer than junction_clean_min_reads clean reads is removed from the
    # splice graph when it is minor at its locus: its read support is below
    # junction_clean_max_locus_ratio of the highest support among the introns overlapping
    # it on the same strand (itself included; 0 tests every intron). Introns of the input
    # GTF (reference annotation, or the guide of a cluster run) are never removed.
    # junction_clean_min_reads 0 disables.
    # An intron that spans the candidate with more than junction_clean_container_margin_nt
    # to spare on BOTH sides (so it contains the candidate and shares neither splice site,
    # e.g. a host-gene intron over a nested gene) does not count among those overlapping
    # introns. A container with an end within the margin, or sharing a splice site, still
    # counts, as do partial overlaps, so alignment slides of a strong junction stay minor.
    # 0: every overlapping intron counts.
    "junction_clean_min_reads": 2,
    "junction_clean_window": 5,
    "junction_clean_max_locus_ratio": 0.05,
    "junction_clean_container_margin_nt": 250,
    # A model that only overlaps a longer one, and has an intron the longer one lacks,
    # cannot be its degradation product. True spares it from that prune.
    "degradation_prune_requires_shared_introns": True,
    # "Uniquely assigned" means exclusively assignable: exactly one compatible
    # isoform. One definition feeds every consumer -- the novel-isoform floor and
    # frac_gene_unique_reads. unique_read_filter_min_frac no longer decides
    # uniqueness; it is retained only as a decision-log diagnostic so the divergence
    # from the old threshold stays observable.
    # Substitute an absolute count of full-splice-match reads for the relative
    # unique-read fraction when deciding a model is too weakly supported. The
    # default 0 keeps the fraction. On chr20 ref-guided a gate of 2 moved
    # precision 0.329 -> 0.363, dropping 268 false chains for 10 true ones, where
    # tightening the fraction to 0.02 reached the same precision at a cost of 58
    # more true chains -- the gain is in the quantity, not the cut.
    "min_FSM_reads_gate": 0,
    #
    ##########
    # assembly
    "normalize_max_cov_level": 1000,
    # Normalization keeps every read of a junction seen in fewer reads than the target
    # depth, so that its support is exact. At extreme depth (MALAT1 in single cells)
    # nearly all such junctions are alignment noise and would fill the normalized bam, so
    # where this fraction of the read depth beside a junction amounts to min_intron_support
    # reads (20,000x at the defaults), a rare junction must be annotated, or have at least
    # this fraction of the depth and a splice motif (require_canonical_splice_motif).
    # Reads whose rare junctions all fail are left out of the normalized bam; they are
    # still quantified. None: every rare junction keeps its reads.
    "normalize_junction_min_frac_of_depth": 0.0001,
    "restrict_asm_to_collapse": True,  # if True, no chaining of overlapping/extended paths
    #
    # Splice-graph admission and reconstruction passes. Defaults keep stock behavior;
    # --pasa_mode (or --config_update) relaxes them for curated transcript/EST alignments.
    #
    # Minimum number of reads that must support an intron for it to enter the splice
    # graph (was hardcoded at 2).
    "min_intron_support": 2,
    # False: admit every read junction on the strand the graph is built for, whatever
    # its splice motif. For inputs whose strand was decided upstream (e.g. PASA's
    # spliced_orient), where a non-canonical junction is not evidence of a wrong strand.
    "require_canonical_splice_motif": True,
    # True: reconstruct spliced and unspliced reads together in one pass over one graph,
    # instead of an ME pass followed by an SE pass masked by the ME models. Unspliced
    # reads can then extend and bridge spliced assemblies, as PASA's assembler allows.
    "single_pass_ME_SE": False,
    # PASA's fuzzlength at read level: a read end lying at most this many bp inside an
    # intron of the graph, past a splice site its terminal exon also covers, is trimmed
    # back to that splice site before the read is mapped. 0 = off (PASA uses 20).
    "snap_terminal_overhang_fuzz": 0,
    # Chaining (restrict_asm_to_collapse False) links two compatible, overlapping read
    # paths. With this set, they must also share an intron: reads that overlap only
    # within an exon are not chained, and unspliced reads never chain.
    "chain_requires_shared_intron": False,
    # Set by --pasa_mode (see PASA_MODE_CONFIG above); read by code that behaves
    # differently for PASA inputs.
    "pasa_mode": False,
    # Set by --preassembled_input (see PREASSEMBLED_INPUT_CONFIG above).
    "preassembled_input": False,
    #
    ###############################################
    # chunked parallelism: cutting a contig-strand
    #
    # ON by default: the orientation split runs inside each chunk, concurrently with
    # every other chunk, rather than as a serial pass over the whole bam first.
    # MEASURED 151.2 s against strand-first's 255.2 s on the same input, because the
    # whole-genome split is the single largest serial phase a chunked run has and
    # strandless does not have it at all. The two orientations of an interval then
    # share one extraction -- one mini FASTA, one mini GTF, one pass over the region.
    #
    # Stages 4 and 5 are identical either way: each still receives one
    # orientation-pure bam for one chunk. Strandless changes WHERE the split happens,
    # not whether reads are processed per strand.
    #
    # Opt out with --chunk_by_strand, which restores the strand-first ordering.
    # There is no correctness reason to: chunked-vs-unchunked parity is measured in
    # both modes. It exists so a regression can be bisected against the older path.
    "strandless_chunks": True,
    #
    # A contig-strand is split into chunks that are normalized and processed
    # independently, then merged. Both values below are in MEGABASES.
    #
    # Target cut positions sit at multiples of this across the contig, so a
    # contig gets roughly length / approx_MB_per_cut chunks with no cap: chr20
    # (64.4 Mb) gets 6, chr1 (248.9 Mb) gets 25. Sizing is by SPAN, not by
    # alignment or gene count, so a chunk's coordinates are predictable from the
    # contig length alone.
    "approx_MB_per_cut": 10,
    # TOTAL width of the search window centred on each target, in megabases --
    # the whole window, not the half-width. A target at T is searched over
    # [T - wiggle/2, T + wiggle/2], so the default 1 means T +/- 0.5 Mb. This is
    # the MAXIMUM radius, not the radius searched: the selector starts small and
    # widens progressively, stopping as soon as a compliant position severs
    # nothing.
    #
    # ABSOLUTE, and deliberately not derived from approx_MB_per_cut. THE
    # MISREADING TO PREVENT is making this proportional to the spacing, which
    # looks tidy because 10% of the shipped 10 Mb spacing is exactly this 1.
    # Measured on HG002 PacBio Kinnex at 2 Mb spacing, de novo, counting the
    # retained primary alignments the cuts sever:
    #
    #     contig | 20 kb window | 200 kb window | 1 Mb window
    #     chr21  |          940 |           743 |          0
    #     chr1   |         2598 |            87 |          0
    #
    # A proportional rule would give 200 kb at 2 Mb spacing, which still severs
    # 743 alignments on chr21 where this absolute 1 Mb severs none. And chr1 and
    # chr21 disagree 8.5-fold at identical parameters -- 87 against 743 -- because
    # chr1 offers 6,258 read-free gap runs to chr21's 1,295. The distance a search
    # must travel is a property of the sequence and the library in BASES: the
    # closest zero-cost grid position sits up to 382.8 kb from a chr21 target and
    # 348.3 kb from a chr1 one. It tracks the GENOME, not the geometry, so it
    # cannot be expressed as a fraction of the chunk.
    #
    # Callers testing a finer spacing may of course pass a smaller window, and a
    # run that then severs reads is not a malfunction: the selector still places
    # the best position it can reach and reports what that cost.
    "approx_MB_per_cut_wiggle_window": 1,
    # What a severed MULTI-EXON alignment costs cut selection, against 1 for a
    # monoexonic one. Severing is a cost to minimise and never a veto -- at depth
    # every base is covered, so a rule forbidding it would decline every cut --
    # but the two are not worth the same: a spliced alignment carries junction
    # evidence, which is what the splice graph's edges are built from, while a
    # monoexonic one carries none. 10 makes one severed junction-bearing read
    # outweigh nine severed monoexonic ones.
    "chunk_severed_multiexon_weight": 10,
    #
    # The remaining chunking constants. Each of these previously existed as two
    # to four independent copies across LRAA, ChunkedRun, select_contig_cut_points
    # and normalize_bam_by_strand, all of which happened to agree. A divergence
    # would not have surfaced as a mismatch: the values are baked into the
    # stage-2 cache token, so one copy moving turns a stale cache entry into a
    # HIT that reuses the old geometry while asserting the new parameters.
    #
    # Resolution in bases at which read depth is measured when scoring candidate
    # cut positions, and the grid the normalizer's depth windows sit on. The two
    # must be the same number or normalization thins differently on either side
    # of a boundary.
    "chunk_depth_window": 100,
    # Bases of clearance a cut must leave on both sides of every annotated locus.
    # 4x the largest boundary-snapping distance in this file (50 bp:
    # max_dist_between_alt_TSS_sites, max_dist_between_alt_polyA_sites,
    # TSS_window_read_enrich_len), so no snapping can reach across a cut.
    "chunk_margin": 200,
    # Absolute reference coordinate the depth-window grid is anchored to, so the
    # same locus lands in the same window whether it is normalized whole or as
    # part of a chunk.
    "chunk_grid_origin": 0,
    # Seed for the normalizer's reproducible down-sampling.
    "chunk_random_seed": 42,
    #
    #######
    # quant
    "num_total_reads": None,  # for TPM and filtering - set by CLI or within LRAA by counting bam records
    "run_EM": True,
    "max_EM_iterations_quant_only": 250,  # don't set too high, as even at 1000 small biases get greatly amplified.
    "aggressively_assign_reads": False,
    "rescue_unassigned_reads_via_transcriptome_alignment": True,
    "rescue_unassigned_minimap2_preset": "auto",
    "rescue_unassigned_minimap2_filter_fraction": 0,
    # Fraction of a read's length that must align to the target transcript before the
    # alignment can be accepted as rescue evidence. Measured as aligned length over
    # read length (clipping excluded from the numerator), not as matched bases, so
    # platform error rates do not make it unsatisfiable -- mismatches are bounded
    # separately by rescue_unassigned_min_per_id. A partial alignment describes a read
    # that only locally resembles the target and must not count as support for the
    # whole isoform. 0 disables the check.
    "rescue_unassigned_min_aligned_read_frac": 0.95,
    "rescue_unassigned_min_per_id": None,
    # Longest insertion or deletion tolerated in a transcriptome rescue alignment.
    # A read that skips or inserts this many bases relative to the target disagrees
    # with it structurally rather than by sequencing error, so the alignment is
    # declined and the read keeps its genome alignment.
    #
    # Calibrated on chr20 reads whose genome intron chain exactly matches an
    # annotated transcript, realigned to that transcript's cDNA: for correctly
    # placed reads the largest deletion observed was 32 (PacBio HiFi, p99.9 = 15)
    # and 45 (ONT cDNA, p99.9 = 37); insertions reach p99.9 of 12 and 13. The
    # defaults sit below those maxima deliberately -- rejecting ~0.3% of correctly
    # placed reads on either platform buys a bar low enough to catch exon-sized
    # disagreement, which error-calibrated caps would not. The HiFi block lowers
    # this to 10. 0 disables the check.
    "rescue_unassigned_max_indel_length": 30,
    # When True, weight ambiguous read assignments by agreement of read 3' ends with transcript 3' ends
    # (previously "use_weighted_read_assignments" which weighted by both 5' and 3' ends)
    "weight_reads_by_3prime_agreement": True,
    # XW coverage-normalization weights are honoured unconditionally and have no setting.
    # A weight is present exactly where thinning happened, and an untagged read weighs 1
    # (Pretty_alignment.get_normalization_weight), so honouring the tag is a no-op on a bam
    # nobody thinned -- which makes weighting a property of the DATA rather than a mode.
    # The input roles are what guarantee that: --bam must be the full library and
    # --bam_for_sg must already be normalized, both checked in LRAA's setup.
    #
    # A single pass may still opt out, via _populate_read_multi_paths(weight_reads=False).
    # Discovery's pre-filter quantification does, because its isoform gates mix EM-derived
    # quantities that follow a weight with integer tallies that cannot.
    #
    # One acceptance probability per read is a precondition, and it holds by
    # construction rather than by a check: alignment intake discards secondary and
    # supplementary records unconditionally, so a read reaches weighting as at most
    # one record.
    # Diagnostic dumps for evaluating a streaming assignment pass, all off unless set to
    # an output prefix via --config_update. They must exist here with defaults or
    # --config_update rejects them as unknown keys.
    #
    # dump_read_path_map      read name -> the canonical path chosen to represent it
    # dump_mp_fraction_table  canonical path -> the fractional split over transcripts
    # dump_rescue_candidates  read name -> why it is a rescue candidate, written by the
    #                         batch path and by the streaming path under distinct names so
    #                         the two populations can be diffed read for read. Counts alone
    #                         would let two different sets of the same size look equal.
    #
    # The first two are keyed on canonical paths (feature type plus genomic coordinates)
    # rather than node or multipath ids, since those are process-global counters and drift
    # between runs.
    "dump_read_path_map": None,
    "dump_mp_fraction_table": None,
    "dump_rescue_candidates": None,
    # Two-pass alternative to the default final quantification, ON by default since
    # v0.25.0 (see --no_stream_reads). The first pass quantifies normally against
    # the coverage-normalized bam; the second streams the full bam, looks each
    # read's path up in the table the first pass produced, writes its tracking row
    # and forgets it. Nothing per-read is retained, which is what makes a
    # billion-read library tractable -- the non-streaming path holds each shard's
    # alignments and every read name it will report.
    #
    # This reports one expectation step at the first pass's abundances, where the
    # non-streaming path re-estimates them, so its counts are close to but not
    # identical with the non-streaming path's. --no_stream_reads reverts to the
    # pre-v0.25.0 single-pass, in-memory behaviour.
    "stream_reads": True,
    # No key here bounds how much of a streamed unit the first pass's table has to answer.
    # How much it DID answer -- the served fraction -- is reported per contig-strand by
    # StreamingQuant and gated on by nothing. A max-unseen-path-read-fraction tripwire used
    # to sit here at 0.25 and was enforced after the streaming loop returned, by which point
    # every read had been mapped, looked up, written to the tracking file and dropped: it
    # refused a complete and correct output for having been slow, and no threshold value
    # makes that right. It was also blind to the failure that matters -- a miss resolves
    # with the same theta the first pass would have used, so if pass 1 was starved theta is
    # unreliable for the cache HITS too, and a high hit rate over unusable abundances passed
    # in silence. A correctness gate belongs on pass 1, asking whether its abundance
    # estimates are usable, BEFORE pass 2 spends the work; not implemented here.
    # Rescue candidates against the local transcriptome from inside the streaming pass,
    # using a resident mappy index instead of the batch path's minimap2 subprocess. This
    # bare key is only the FALLBACK baseline for callers that read it directly (e.g.
    # ChunkedRun.py's own standalone parser); LRAA's own CLI does not read it as a static
    # default any more. Since --stream_reads is on by default and transcriptome rescue is
    # on by default, forcing this flat False would make every default invocation refuse
    # itself (--stream_reads requires transcriptome rescue turned off, unless
    # --stream_reads_rescue_unassigned is given -- see LRAA's guard). So the CLI resolves
    # --stream_reads_rescue_unassigned's default dynamically, to whatever transcriptome
    # rescue itself resolves to, unless the caller states either flag explicitly. See
    # --no_stream_reads_rescue_unassigned to opt out even though rescue stays on
    # elsewhere.
    #
    # The candidate population is exactly the one the batch path collects at its three
    # gated sites -- reads the extractor discarded for low_perID, reads whose graph path
    # contains a spacer, and reads with no graph path -- so the two paths target the same
    # reads. Measured identical on ONT chr20, read for read: 14,455 of 120,370 records.
    # The batch path's fourth category is deliberately NOT included here; see the key
    # below. Outcomes may still differ: mappy exposes no equivalent of minimap2's -f, and
    # no alignment score, so best-hit ranking falls back to matched-minus-NM. See
    # pylib/StreamingRescue.py.
    "stream_reads_rescue_unassigned": False,
    # Extend streaming rescue to the fourth candidate category: reads that DID map to a
    # graph path, but whose path matched no target. Off by default, and behind its own
    # flag rather than the one above, because this category is the one place the two
    # paths cannot target the same reads. The batch path derives it from its own first
    # pass; under --stream_reads that first pass reads the coverage-normalized bam while
    # the stream reads the full one, so the streaming population is a strict superset.
    # Measured on ONT chr20: batch 3,442, streaming 11,196, batch-only 0. Enabling it
    # therefore rescues against a larger candidate set than the batch path would, which
    # is a deliberate extension rather than a reproduction of it.
    "stream_reads_rescue_unassigned_to_targets": False,
    "EM_alpha": 0.01,  # regularization
    "EM_convergence_tol": 1e-6,  # L2 change in normalized abundances; shared by both EM passes
    # Assignment fraction at or above which the SUPERSEDED criterion counted a read
    # as uniquely assigned. It no longer decides uniqueness anywhere -- exclusive
    # assignability does -- and is read only to record how far the two diverge, as the
    # decision log's near_unique and effectively_unique columns.
    "unique_read_filter_min_frac": 0.9995,
    # low-memory tuning knobs (now implicit defaults: always avoid in-memory read-name storage; always track spans)
    #
    ######
    # single cell
    "cell_barcode_tag": "CB",
    "read_umi_tag": "XM",
    ######
    # parallelization
    #
    "min_mpgn_component_size_for_spawn": 150,
    "no_cleanup": False,
    ######
    # resource monitoring
    "resource_monitor_enabled": True,
    # How often a row is WRITTEN. RSS is sampled far more often than this and
    # each row carries the high-water mark over its interval, so the peak does
    # not depend on this value; it only decides how much shape the time series
    # has. 60 s used to be the sampling rate too, against a median work unit of
    # ~53 s, which left most units with a single spot reading.
    "resource_monitor_interval": 15.0,  # seconds
    "resource_monitor_include_children": True,
    ######
    # progress monitoring
    # read mapping to graph stage
    "show_progress_mapping": True,       # emit progress while mapping read alignments to the splice graph
    "mapping_update_every_n": 10000,     # fallback: update every N reads processed
    "mapping_update_interval_sec": 2.0,  # fallback: or at least this often in seconds
    # logging cadence for mapping stage (separate from stderr progress); set None or 0 to disable
    "mapping_log_progress_interval_sec": 30.0,
    # splice-graph population logging cadence (coverage + intron scan); set None or 0 to disable
    "splice_graph_log_progress_interval_sec": 30.0,
    # component/timing instrumentation (post itree validation)
    "log_splice_graph_component_timing": True,  # emit timing/memory stats around connected component discovery
    "log_splice_graph_merge_progress_interval_sec": 120.0,  # optional interval (sec) for progress during exon segment merging (0 disables)
    "log_splice_graph_debug_counts": True,  # log node/edge counts at key refinement checkpoints
    # log level under --debug: "DEBUG" writes every debug file and the decision-level
    # messages (filters, pruning, terminal adjustments); "TRACE" adds the per-read and
    # per-read-x-model messages (read mapping, read-to-transcript compatibility,
    # alignment segments, path scoring), ~99% of a full log (KLC1 minigenome: 2 GB,
    # 13 M lines, vs 14 MB at DEBUG). Use TRACE to follow single reads.
    "debug_log_level": "DEBUG",
    # coverage reset progress (recompute base coverage from pretty alignments)
    "show_progress_cov_reset": True,          # show progress while recomputing base coverage
    "cov_reset_update_every_n": 5000,         # fallback: update every N alignments processed
    "cov_reset_update_interval_sec": 2.0,     # fallback: or at least this often in seconds
    # input transcript integration progress
    "show_progress_integrate_transcripts": True,
    # quant: assign reads to transcripts stage
    "show_progress_quant_assign": True,  # emit periodic progress updates during read->transcript assignment
    "use_tqdm_progress": True,           # if tqdm is available, prefer tqdm-based progress bar
    "progress_update_every_n": 1000,     # update every N multipath-count pairs processed (set None to disable count-based updates)
    "progress_update_interval_sec": 5.0, # or at least this often in seconds (set None to disable time-based updates)
    # isoform reconstruction progress (selection of best transcript paths within large components)
    # emit periodic INFO logs while iterating scored paths; set interval <=0 to disable
    "iso_recon_progress_interval_sec": 120.0,
    # emit progress every N path iterations (in addition to time-based interval); set <=0 to disable
    "iso_recon_progress_every_n": 250,
    # pruning phases (splice graph refinement) optional progress intervals (sec); set <=0 to disable
    "prune_introns_progress_interval_sec": 60.0,
    "prune_unspliced_exons_progress_interval_sec": 60.0,
    # finalize splice graph (interval tree + node indexing) progress logging
    # emit periodic logs while populating interval trees for very large graphs
    # time-based interval (sec); set <=0 to disable
    "finalize_splice_graph_progress_interval_sec": 60.0,
    # count-based logging: every N nodes processed (set <=0 to disable)
    "finalize_splice_graph_progress_every_n": 10000,
    # connected component discovery progress (second pass included)
    # time-based interval (sec); set <=0 to disable
    "cc_discovery_progress_interval_sec": 60.0,
    # count-based logging: every N nodes considered (set <=0 to disable)
    "cc_discovery_progress_every_n": 25000,
    # TSS pruning progress controls
    "tss_prune_progress_interval_sec": 60.0,
    "tss_prune_progress_every_n": 500,
    # PolyA pruning progress controls
    "polya_prune_progress_interval_sec": 60.0,
    "polya_prune_progress_every_n": 500,
    # node→component assignment progress controls
    "component_assign_progress_interval_sec": 60.0,
    "component_assign_progress_every_n": 20000,
    # multipath graph build progress
    "mp_graph_build_progress_interval_sec": 60.0,
    "mp_graph_build_progress_every_n": 10000,
    # multipath component discovery progress
    "mp_component_discovery_progress_interval_sec": 60.0,
    "mp_component_discovery_progress_every_n": 5000,
    # multipath pruning progress (large component removal, node pruning)
    "mp_prune_progress_interval_sec": 60.0,
    "mp_prune_progress_every_n": 10000,
    ######
    # disk-backed storage backend for read tracking stores
    # choices: 'auto' (prefer lmdb if available, else sqlite), 'lmdb', 'sqlite', 'memory'
    # default changed to 'memory' for faster runs when persistence is unnecessary
    "store_backend": "memory",
    ######
    # oversimplify (best-overlap) mode
    # When enabled via CLI --oversimplify <contig[,contig2,...]>, specified contigs in quant-only runs
    # will bypass graph/EM and assign each read to the single best-overlapping reference transcript.
    "oversimplify_enabled": False,
    "oversimplify_contigs": [],  # list of contig names (e.g., ["chrM", "MT"]) to treat with simplified assignment
    # Gene-body counting (single-nucleus / pre-mRNA), pylib/GeneBodyAssigner.py and
    # docs/single_nucleus_intronic_gene_counts.md. Needs --stream_reads; in discovery mode
    # it rides on the final quant of the assembled models. When on, every retained read
    # of the final quant is also written to <prefix>.quant.gene_body.tracking.gz: reads
    # isoform quant assigns keep that assignment (EM split summed per gene); reads it leaves
    # unassigned (intronic, partial, novel junctions) go to the most appropriate same-strand
    # gene. Each row carries a spliced/unspliced/ambiguous class. quant.expr and
    # quant.tracking are unchanged either way.
    "gene_body_counts": False,
    # candidate gene: its span (first exon start .. last exon end) must hold this fraction
    # of the read's aligned bases
    "gene_body_min_read_frac_in_span": 0.5,
    # bp of exonic overlap that counts as exonic evidence in the gene choice, and bp of
    # intronic overlap that makes a read unspliced (U)
    "gene_body_min_feature_bp": 20,
    # a read tied between genes after every rule: "drop" (rows with frac 0) or "split" (1/n)
    "gene_body_ambiguous_policy": "drop",
    # a read tied between genes after the geometric rules is split in proportion to the
    # genes' isoform-assigned reads ("isoform_reads"); "none" goes straight to the
    # innermost-gene rule and then gene_body_ambiguous_policy
    "gene_body_tie_weighting": "isoform_reads",
    # with that weighting, a gene holding at least this share of the tied genes' weight
    # takes the whole read; below it the read is split in proportion
    "gene_body_dominance_frac": 0.9,
    # genes whose transcripts all carry the GTF tag "readthrough_transcript" (GENCODE),
    # or whose gene line carries "readthrough_gene", are never gene-body candidates
    # (their isoform-assigned reads still count). Cell Ranger's references drop them.
    "gene_body_exclude_readthrough_genes": True,
    # Polyadenylation signal annotation.  Defaults are human: the two canonical hexamers
    # and the transcript-sense window LRAA's own PAS analyses used.  Both are settable
    # for other organisms -- plant and many invertebrate signals are more degenerate and
    # sit at different spacings -- via --polyA_signal_motifs / --polyA_signal_window.
    # All motifs must share one length, since the containment bound is derived from it.
    # Besides the PAS and PAS_offset GTF attributes, these decide two things: whether a
    # single-exon model without a PolyA site is kept (require_terminal_evidence_for_
    # monoexonic), and which A-rich PolyA sites may be spared (polyA_IP_veto_spare_PAS_*).
    "polyA_signal_motifs": ["AATAAA", "ATTAAA"],
    "polyA_signal_window": [-40, -10],
    # SQANTI-like classifier (util/SQANTI-like_cats_for_reads_or_isoforms.py): an FSM is
    # also reported as full-length against each matching reference isoform whose 5' and
    # 3' ends both lie within this many bases of the query's ends (column
    # FSM_full_length_isoforms). Annotation only; set via that script's --config_update.
    "sqlike_fsm_full_length_max_end_dist": 50,
}


# --- trusted known-polyA endorsement source (--polyA_known) -------------------
# Lazily parse the --polyA_known file (BED or GTF) into {(contig, strand): sorted[pos]}
# of 3' cleavage coordinates, cached by path. These are TRUSTED external assertions of
# cleavage, taken at face value -- unlike the --gtf-derived default, no InternalPriming
# filtering is applied here (that filtering lives in the reference-termini fallback in
# Splice_graph._collect_reference_three_prime_ends). Consumed by the internal-priming
# veto reprieve in Splice_graph and TranscriptFiltering.
_KNOWN_POLYA_ENDS_CACHE = None
_KNOWN_POLYA_ENDS_CACHE_PATH = None


def _parse_known_polyA_file(path):
    ends = {}  # (contig, strand) -> set(positions)

    def _add(contig, strand, pos):
        if strand not in ("+", "-") or pos is None:
            return
        ends.setdefault((contig, strand), set()).add(int(pos))

    is_gtf = path.lower().endswith((".gtf", ".gff", ".gff3"))
    with open(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith("#") or line.startswith("track"):
                continue
            f = line.rstrip("\n").split("\t")
            if is_gtf:
                # transcript lines only: 3' end = end on '+', start on '-'. Exon lines
                # would endorse internal exon boundaries, which are not cleavage sites.
                if len(f) < 8 or f[2] != "transcript":
                    continue
                contig, strand = f[0], f[6]
                pos = int(f[4]) if strand == "+" else int(f[3])
                _add(contig, strand, pos)
            else:
                # BED: chrom start end name score strand ... ; the cleavage site is the
                # 1-based end coordinate (matches LRAA's own *.PolyA.bed convention,
                # start=pos-1, end=pos), and strand is column 6.
                if len(f) < 6:
                    continue
                _add(f[0], f[5], int(f[2]))
    return {k: sorted(v) for k, v in ends.items()}


def known_polyA_three_prime_ends(contig_acc, strand):
    """Trusted cleavage 3' ends from --polyA_known for (contig_acc, strand).

    Returns None when --polyA_known is unset (caller then uses its reference-termini
    fallback), or a sorted list (possibly empty) when the file is configured.
    """
    global _KNOWN_POLYA_ENDS_CACHE, _KNOWN_POLYA_ENDS_CACHE_PATH
    path = config.get("polyA_known")
    if not path:
        return None
    if _KNOWN_POLYA_ENDS_CACHE is None or _KNOWN_POLYA_ENDS_CACHE_PATH != path:
        _KNOWN_POLYA_ENDS_CACHE = _parse_known_polyA_file(path)
        _KNOWN_POLYA_ENDS_CACHE_PATH = path
    return _KNOWN_POLYA_ENDS_CACHE.get((contig_acc, strand), [])


def resolve_min_polya_iso_fraction(
    min_isoform_fraction, min_polya_iso_fraction_override=None
):
    if min_polya_iso_fraction_override is None:
        return min_isoform_fraction

    return min_polya_iso_fraction_override

# Default read-store backend: favor in-memory unless caller overrides later (CLI/env).
if "LRAA_READSTORE_BACKEND" not in os.environ:
    try:
        os.environ["LRAA_READSTORE_BACKEND"] = str(config.get("store_backend", "memory"))
    except Exception:
        pass

# Global, per-run external stores for read tracking (set at runtime by entry script)
# When set, MultiPath.get_read_names() can stream read names via these stores even when
# in-memory read name retention is disabled.
READ_NAME_STORE = None  # type: ignore
MP_READ_ID_STORE = None  # type: ignore

# Per-run map from compact read ID to the coverage-normalization weight the read
# carries -- the reciprocal of its acceptance probability, taken from the bam's XW
# tag. Summing these rather than counting reads is what recovers the support an
# unnormalized bam would have shown, so quantification must consult it wherever a
# multipath's read tally stands in for abundance.
#
# Keyed on the ID rather than the name because MultiPath._coerce_read_identifier is
# a pure function of the read name: every path that rebuilds a multipath -- the
# genome pass, transcriptome rescue after minimap2 has discarded the tag, and any
# split or clone -- arrives at the same key without having to carry the weight
# along. A read absent from the registry weighs 1, so an unnormalized bam and a bam
# predating the tag both quantify exactly as they did before.
READ_WEIGHT_REGISTRY = {}  # type: ignore


def reset_read_weight_registry():
    """Drop every recorded weight. Call when a quant pass starts reading a bam.

    Weights belong to one bam. A run can pass over several -- the splice graph reads
    the normalized bam while quantification reads the original, and discovery quants
    twice -- and a weight surviving from one into another would be applied to reads
    that never carried it, silently scaling support in the arm that is supposed to be
    the control.
    """
    READ_WEIGHT_REGISTRY.clear()


def register_read_weight(read_id, weight):
    """Record one read's normalization weight; the last write wins.

    Acceptance probability is a property of an alignment record, not of a read, so a
    read with several records has several candidate weights. The caller resolves that
    by writing exactly one authoritative value: the weight of the record whose path
    was actually chosen to represent the read. Overwriting rather than combining
    keeps this honest -- a maximum or a sum over competing records would describe a
    read that was never observed that way.

    Under DEBUG a repeat write must agree with what is already recorded. The only
    legitimate repeat is the provisional write for a read whose chosen record turns
    out to be the one already used, so a disagreement means a read is being described
    two different ways.
    """
    if read_id is None:
        return
    try:
        w = float(weight)
    except (TypeError, ValueError):
        return
    if not (w > 0.0):
        return
    key = int(read_id)
    if DEBUG:
        prior = READ_WEIGHT_REGISTRY.get(key)
        if prior is not None and abs(prior - w) > 1e-9:
            raise RuntimeError(
                "conflicting normalization weights for read id {}: {} then {}".format(
                    key, prior, w
                )
            )
    READ_WEIGHT_REGISTRY[key] = w


def read_weight_for_id(read_id):
    """This read's weight, or 1 when it was never thinned."""
    try:
        return READ_WEIGHT_REGISTRY.get(int(read_id), 1.0)
    except (TypeError, ValueError):
        return 1.0


# Read IDs of the synthetic multipaths injected for input transcripts. They give the
# reference structure a template in the graph, but they are not observations, so path
# scoring excludes them: a path supported by nothing but these has no read evidence and
# must not be selected as a candidate. Populated per splice graph while incorporating
# input transcripts, and cleared when a new multipath graph is built.
SYNTHETIC_READ_IDS = set()

# Barcodes accepted as real cells, from --cell_list. Empty means no list was given,
# in which case the supporting-cell filter trusts every barcode in the BAM, which
# is only safe when the BAM was already restricted to called cells (as
# util/sc/partition_bam_by_cell_cluster.py does).
CELL_ROSTER = set()
