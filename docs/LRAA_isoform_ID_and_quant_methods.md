# LongReadAlignmentAssembler (LRAA) Methods

## Overview

We developed LongReadAlignmentAssembler (LRAA) as a method for transcript isoform discovery and
quantification from long-read RNA sequencing data. LRAA reconstructs full-length transcript
isoforms by constructing a splice graph from read-supported exons and introns, enumerating
read-consistent paths through this graph, and selecting high-confidence isoforms via iterative
best-path extraction. Isoform abundances are estimated using an expectation-maximization
algorithm that resolves ambiguous read assignments.

LRAA operates in three modes: (1) annotation-free isoform discovery and quantification,
requiring only aligned reads and a reference genome; (2) reference annotation-guided isoform
discovery and quantification, where known gene models inform splice-graph construction and
filtering; and (3) quantification-only mode, where isoform discovery is bypassed and reads are
directly assigned to provided reference isoforms for abundance estimation via EM.

LRAA was primarily developed for PacBio HiFi data, which provides high base accuracy (>99%) and
enables precise inference of transcription start sites (TSS) and polyadenylation (PolyA) sites
from read termini. The method operates in HiFi mode (`--HiFi` flag) for PacBio datasets,
activating stringent filtering parameters optimized for high-accuracy reads. LRAA also supports
Oxford Nanopore (ONT) data in default mode, which relaxes filtering thresholds to accommodate
higher sequencing error rates. Unless otherwise noted, parameter values and algorithmic
decisions described below reflect HiFi mode configuration.


## Input and Preprocessing

LRAA requires coordinate-sorted, indexed BAM files of long RNA-seq reads aligned to a reference
genome (typically via minimap2), along with the reference genome in FASTA format. Reference
gene annotations in GTF format are required for quantification-only or reference
annotation-guided isoform discovery modes. Annotation-free isoform identification and
quantification only requires the input alignment bam and refernece genome files.

Filtering of alignments: Stringent quality filters are applied during read ingestion. Reads
below minimum mapping quality (1) are discarded. In HiFi mode, reads below 98% identity are
filtered to leverage high base accuracy and reduce alignment artifacts; for ONT data, this
threshold is relaxed to 80%. LRAA processes primary, non-supplementary alignments only, and this
is not configurable: secondary and supplementary records are discarded both where the BAM is
split by alignment orientation (`util/separate_bam_by_strand.py:62-66`) and again at read
ingestion (`pylib/Bam_alignment_extractor.py:139-145`), alongside duplicate, QC-failed, and
unmapped records. Both stages additionally discard outright any alignment carrying an intron
(CIGAR `N` operation) longer than `--max_intron_length`, default 200,000
(`util/separate_bam_by_strand.py:74-75`, `pylib/Bam_alignment_extractor.py:147-154`); 0 or a
negative value disables that filter. Discarding the alignment is a change in kind rather than
degree: the same threshold otherwise only prunes an overlong intron from either terminus of a
pretty alignment (`pylib/Pretty_alignment.py:330,341`) and drops the overlong intron edge from
the splice graph (`pylib/Splice_graph.py:1515`), leaving an alignment that still spans the
distance and still contributes its remaining structure as evidence. The two stages share one
implementation of the rule, `Util_funcs.has_disqualifying_long_intron`, so an alignment whose
intron the graph declines to model is also unavailable to read assignment. The strand split is
the first stage of depth normalization and so is skipped by `--no_norm` or
`--normalize_max_cov_level 0` (`LRAA:1385-1440`); read ingestion is not, so the discard governs
abundance estimation regardless of normalization settings.

Rescue of structurally problematic reads: An optional rescue pass
(`--rescue_unassigned_reads_via_transcriptome_alignment`) realigns reads that fail normal
splice-graph or isoform assignment against local multi-exon transcript sequences from the
current contig and strand. It applies in two phases, and the eligible reads differ between
them. During reference-guided isoform discovery, only reads with no path through the splice
graph are eligible, such as those discarded as `DISCARDED-SPACER` or filtered from genomic
assignment because their alignment percent identity falls below the configured threshold. A
read that does have a path but is incompatible with every supplied reference model is
deliberately excluded, because that incompatibility is the evidence for a novel isoform and
realigning the read onto a reference structure would suppress the isoform it supports. During
quantification, reads incompatible with all candidate isoforms are also eligible, where the
candidates are the isoforms being quantified rather than the supplied annotation. Accepted
rescue alignments must collapse to a single merged transcript-coordinate block after the same
short-indel compaction logic used for genomic pretty alignments, and at least 95% of the read's
length must align to the target transcript (`rescue_unassigned_min_aligned_read_frac`). The
coverage requirement is measured as aligned length over read length rather than as matched
bases, so platform error rates do not make it unsatisfiable; mismatches are bounded separately
by `rescue_unassigned_min_per_id`. Percent identity alone is computed over the aligned portion
and is therefore blind to clipping, which would let a read that resembles the target over only
a short stretch count as support for the whole isoform. Rescued reads are then projected back
onto splice-graph node paths and included in the normal quantification EM, rather than being
assigned in a separate post-processing step.

Normalization of read coverage for isoform discovery: To reduce computational requirements in
ultra-high-coverage regions, alignments are thinned toward a target read depth of 1000x before
splice-graph construction, independently per alignment orientation: the BAM is split on
`read.is_forward` (`util/separate_bam_by_strand.py:239`), and nothing in the default path infers
a transcribed or biological strand. Acceptance follows local depth, so reads are retained in
full wherever coverage already sits below the target and thinned only where it does not. Because
any depth-dependent acceptance rate varies along the genome, each retained read records the
reciprocal of its acceptance probability, and the splice graph sums those weights rather than
counting reads — inverse-probability weighting, the Horvitz–Thompson estimator, whose expected
value equals the unthinned count for any acceptance rate and any mixture of rates within one sum.
Support therefore remains on the scale of the original BAM, and the relative quantities that
graph filtering compares are preserved; the precision of any one such sum is set by the number of
reads retained in it, approximately its inverse square root, which is what the following
exemption addresses. Reads carrying a junction supported by fewer reads than the target are
retained in full, making support for scarce junctions exact
rather than estimated. That exemption is unconditional, and acceptance is a per-read random draw
rather than a quota, so `--normalize_max_cov_level` is a target and not a ceiling: realised depth
can exceed it (`util/normalize_bam_by_strand.py:275,316-319,332-335`). Reported abundances are
counts on the scale of the full unnormalized BAM in either quantification mode, but they reach
that scale by different routes. With `--no_stream_reads`, a single pass reads the unnormalized BAM
and estimates abundances from it directly. Under the default two-pass streaming path, the
abundance-estimating first pass reads the normalized BAM and the second pass streams the
unnormalized BAM, assigning every read from the isoform proportions the first pass settled on
(`LRAA:5702-5703`); library-scale counts are therefore taken over every read, while the isoform
proportions within a read-sharing component are estimated from XW-weighted support, which divides
the acceptance rates back out. That weighting is unconditional and has no setting: `--bam` must be
the full library and carry no `XW` tag, while a coverage-normalized BAM supplied as `--bam_for_sg`
must carry one, so a weight is present exactly where thinning happened and an untagged read weighs
1. See
`docs/coverage_normalization.md` for the procedure, the `XW` tag, and its parameters, and
`docs/streaming_quantification.md` for the two-pass path.

Correction of alignments at soft-clipped termini: Long reads often contain soft-clipped bases
at alignment boundaries when short segments fail to align across splice junctions to adjacent
exons. Optionally, LRAA examines soft-clipped termini in the splice graph context and realigns
them to connected exon segments to incorporate legitimate exonic extensions. Soft-clipped
regions at 3' ends containing ≥7 adenines (or thymines for reverse strand) comprising ≥80% of
the sequence are identified as post-transcriptional polyA tails and removed, revealing the
genomic polyadenylation site.

## Splice-Graph Construction

For each genomic contig and strand, LRAA constructs a directed acyclic graph representing the
exon-intron architecture inferred from read alignments. Graph nodes correspond to contiguous
genomic intervals supported by read coverage (exon segments) or splice junctions (introns).
Adjacent exon segments separated by less than 50 bp with no intervening splicing are merged.
Introns supported by spliced read alignments become nodes that connect the corresponding exon
nodes in the graph.

Read support is quantified differently for exon and intron nodes. For introns, each read
spanning the junction increments the intron's support count. For exons, genomic base coverage
is accumulated across all aligned reads, then the mean coverage across the exon segment's
coordinates is computed and assigned as the node's support value. These support metrics are
used throughout downstream filtering and scoring steps.

In HiFi mode, TSS and PolyA sites are explicitly inferred from read boundary clustering. Reads
terminating with minimal soft-clipping (≤0 bases) within a 50 bp window are aggregated to
define boundary candidates. Before that test is applied, a leading untemplated-G run of up to
3 bases is stripped from the 5' end (`max_untemplated_G_at_TSS`, and its reverse-complement
C-run on reverse-strand alignments), mirroring the polyA conversion applied at the opposite
terminus. Reverse transcriptase adds these non-genomic G's opposite the cap during template
switching, so they are positive evidence of a genuine transcript start rather than
misalignment; without the strip the zero-soft-clip requirement disqualifies precisely the
reads that carry that evidence. Only pure G-runs qualify, so a clip beginning with any other
base is still treated as a misalignment. A candidate site is retained if supported by at least
5 reads representing ≥5% of gene-level read coverage. TSS and PolyA nodes are integrated as
first-class graph features that influence downstream isoform selection.

To remove spurious features arising from alignment errors, the graph is filtered using several
criteria. Introns supported by fewer than 2 reads are removed unless they match known junctions
from a provided reference annotation. For competing splice junctions at the same donor or
acceptor site, minor junctions representing less than 1% (HiFi mode) or 3% (ONT mode) of total
junction support are pruned (`_prune_spurious_introns_shared_boundary`). A second rule applies
the same threshold over a wider scope: within an exon island — a maximal run of adjacent exon
segments — every incident intron is compared against the single strongest intron anywhere in
that island, and those below the threshold are removed (`_prune_low_support_introns`). Because
the same-site rule runs first, the island rule only ever removes junctions sharing neither donor
nor acceptor with the intron they are judged against: across the graph builds that determine
emitted models this accounts for 100% of removals on both chr20 and chr19 (717 of 717), and no
same-site island member falls below the threshold at all (0 of 6,205, minimum surviving ratio
0.0101). Islands can span more than one gene — 12.8% of chr20 islands and 15.9% of chr19's, up
to eight genes — rising to 33% and 37% among those where the rule fires, so a weakly expressed
transcript's junction may be judged against a neighbouring gene's dominant junction.
In isoform discovery, both rules spare a junction with at least `min_reads_retain_alt_intron` (5)
reads that amount to at least `min_frac_retain_alt_intron` (0.05%) of the dominant junction's.
Before those rules, isoform discovery also judges each junction by how cleanly its reads align
across it, following the perfectly-aligned-read criterion of ESPRESSO (Gao et al. 2023, Sci Adv,
doi:10.1126/sciadv.abq5072; LRAA's own implementation, `pylib/JunctionQuality.py`). A read is
clean at a junction when its alignment has no mismatch, insertion or deletion within
`junction_clean_window` (5) reference bases of either splice site. An intron with fewer than
`junction_clean_min_reads` (2) clean reads is removed when it is minor at its locus: its read
support is below `junction_clean_max_locus_ratio` (5%) of the highest support among the introns
overlapping it on the same strand, itself included. An intron that spans it with more than
`junction_clean_container_margin_nt` (250) bases to spare on both sides, such as a host-gene
intron over a nested gene, is not counted; a spanning intron with an end within that margin, or
sharing a splice site, is (0 counts every overlapping intron). Introns of the input GTF are exempt.
`junction_clean_min_reads` 0 turns this off.
Short terminal exon segments (≤13 bp in HiFi mode, ≤20 bp
for ONT)
not anchored by TSS or PolyA nodes are removed. Unspliced intervals bridging annotated introns
are retained only if supported by ≥1% of junction coverage, distinguishing genuine intron
retention from unprocessed pre-mRNA. When a reference GTF is provided, known exons and introns
are integrated to further guide graph construction.

Spliced and monoexonic reconstruction use separate graph builds. The spliced (multi-exon) graph
is fed only reads whose alignment carries an intron; by default it does not emit single-exon
models (`ME_graph_emits_monoexonic_models`, off). An intron is a global property of an
alignment, so a spliced read whose junctions fall outside a given window contributes only exonic
blocks there, and allowing the spliced graph to emit single-exon models from such isolated
segments produces over-long monoexonic artifacts that then mask the very reads a monoexonic
reconstruction needs. Single-exon reconstruction is therefore routed to a separate monoexonic
graph built over the same locus, which holds the monoexonic reads and the monoexonic confidence
filters.

An unspliced read lying mostly within the exons of the spliced models is taken for a fragment of one of
them and left out of the monoexonic graph. The exception is where unspliced reads dominate: a read is kept
when the unspliced depth over its span is more than `SE_graph_min_depth_ratio_over_spliced` (default 5)
times the spliced depth, so that a few spliced reads cannot hide a highly expressed single-exon gene. A read
contained in one spliced exon is still left out, unless it begins at a strongly supported capped start.
Within this graph, a PolyA site at which fewer than `SE_graph_min_polyA_read_share` (default 10%) of the
reads reaching it end is dropped, and isoforms are built only from reads assigned a TSS or a PolyA site
(`SE_graph_require_end_on_path`). TSS and PolyA sites of the spliced graph are not used as boundaries here.

Before the monoexonic graph is segmented, a local
intronic coverage floor is subtracted (`SE_subtract_intronic_background`, on by default):
monoexonic reads lying wholly within introns form a near-uniform background that would otherwise
fuse neighbouring features into a single smeared exon segment. Only bases that are intronic in
every spliced model and exonic in none of them are eligible, so nothing the spliced graph called
an exon is decremented, and only introns up to `SE_intronic_background_intron_length_pctile`
(default: the 80th percentile of the locus's distinct intron lengths) are treated, since long
introns are too heterogeneous for a single background estimate to describe.

After filtering, the refined splice graph is partitioned into weakly connected components, each
ideally representing a candidate gene locus. In HiFi mode, TSS and PolyA sites undergo
additional filtering within each component. Sites representing less than 5% of total boundary
read support within their component are removed as likely noise. TSS sites are further examined
for potential RNA degradation artifacts: the graph is traversed along linear exon paths from
each high-support TSS, and alternative TSS sites along this path with ≤20% of the dominant TSS
support are removed as probable 5' degradation products. After this boundary refinement,
components are rediscovered to account for any resulting graph topology changes.

## Labeled Read Path Graph Construction

Each read alignment is represented as a labeled splice graph read path—an ordered sequence of
splice-graph nodes encoding the exon-intron structure traversed by the read. Reads with
identical splice structure are aggregated, and their labeled read paths are compiled into a
directed acyclic graph (Labeled Read Path Graph). Each node in the Labeled Read Path Graph
represents a unique consecutive sequence of splice-graph nodes, annotated with genomic
coordinates, read support count, and boundary flags indicating whether the path begins or ends
at an inferred TSS or PolyA site. Containment relationships are established between nodes where
one path is fully encompassed within another. Importantly, even when splice junctions are
compatible and one path is contained within another, distinct TSS or PolyA annotations prevent
automatic collapsing—such isoforms are retained as separate transcripts representing genuine
alternative transcription start sites or polyadenylation sites. Contained paths lacking
boundary annotations or sharing identical boundaries with their containing path are evaluated
for collapsing based on expression thresholds, as they likely represent incomplete or degraded
transcripts rather than biologically distinct isoforms.

The Labeled Read Path Graph is partitioned into weakly connected components using shared
splice-graph nodes. Each component represents a set of transcripts sharing at least one exon or
intron and is processed independently. To prevent combinatorial explosion in highly complex
loci, components exceeding 1000 nodes (default) are reduced to the 1000 most highly-supported
nodes based on read count, ensuring computational tractability while retaining the most
confidently supported transcript structures.

## Isoform Reconstruction

LRAA reconstructs transcript isoforms from the Labeled Read Path Graph using trellis-based
dynamic programming with iterative best-path extraction. The Labeled Read Path Graph is
unrolled into a trellis indexed by topological order, where each layer corresponds to a labeled
read path node. Dynamic programming aggregates path scores across all possible routes from
source to sink nodes.

Path scores integrate multiple factors: read support (primary weight), boundary consistency
(bonus scores for paths with explicit TSS and PolyA boundaries), and transition penalties for
weak edges or incompatible boundaries. This scoring function prioritizes high-coverage,
boundary-anchored paths while permitting discovery of lower-abundance isoforms in subsequent
iterations.

The highest-scoring path is identified via backtracking through the trellis and materialized as
a transcript. Reads strongly explained by this transcript (≥90% compatibility) are
down-weighted or removed from labeled read path counts. The trellis is rebuilt with updated
counts, and the process repeats until no remaining path exceeds minimum support (default: 1
read) or all reads are assigned.

## Isoform Filtering

Reconstructed isoforms are filtered to remove very lowly expressed and low-confidence
transcripts. Isoforms representing less than 1% of gene-level reads are removed unless they
match annotated transcripts (reference-guided mode) with non-zero expression. This filter is
applied iteratively within each gene: read assignments and isoform fractions are recalculated
via EM after each filtering round, and isoforms are sorted by expression. When a gene has more
than 10 isoforms (default threshold for aggressive filtering), multiple low-abundance isoforms
may be removed in a single round to accelerate convergence. Otherwise, only the
lowest-expressing isoform failing the threshold is removed per round. Iteration continues until
all remaining isoforms satisfy the minimum expression criteria or no further isoforms can be
removed.

A low-fraction isoform is kept when reads attest to its whole structure: at least
`min_FSM_reads_retain_isoform` (5) reads match its intron chain exactly, those reads are at least
`min_FSM_frac_retain_isoform` (0.05%) of the gene's reads, and its chain is not a contiguous part
of another remaining isoform's chain, since truncated reads match such a fragment exactly. Only
the last isoform carrying a given intron chain is kept this way.

A novel spliced isoform must have at least `min_FSM_reads_novel_isoform` (2) reads that match its
intron chain exactly; reads that are only compatible with it do not count. An isoform is novel
when its intron chain matches no reference chain, so in de novo runs every spliced isoform is
subject to this. Reference chains and single-exon isoforms are not, and `--pasa_mode` turns it
off, since a chained model need not have any read spanning its whole chain. An isoform to which at
least `min_frac_gene_reads_spare_novel_isoform` (50%) of the gene's reads, and at least
`min_reads_spare_novel_isoform` (10) reads, are assigned alone is kept without them: dropping it
would leave those reads, typically 5' truncated reads of a long mRNA, with no isoform.

Single-exon transcripts are subject to a minimum expression threshold of 1 TPM to mitigate
false positives from transcriptional noise. Because a monoexonic model has no intron chain to
corroborate it, two further criteria require its reads to agree that a single molecule is
present. At least `min_monoexonic_read_span_peak_frac` of the supporting reads must mutually
overlap at some single base (peak read depth divided by supporting read count), and the ratio
of the model's coverage-depth TPM to its read-count TPM must reach
`min_monoexonic_adjusted_TPM_ratio`. The latter compares read bases landing on the model
divided by model length against a plain read count, so it equals the mean fraction of the model
an individual read covers: near 1 when the reads stack, and near the reciprocal of the read
count when they tile. Both are scale-free, so they measure agreement rather than abundance, and
reads that merely tile a long span -- unspliced pre-mRNA, intronic signal, or a gene body -- no
longer yield a single long monoexonic model. In single-cell data a third criterion applies to
monoexonic models that do not contain a reference model: they must be supported by at least
`min_monoexonic_supporting_cells` distinct cells. Reads drawn entirely from one cell describe a
single amplification event rather than a transcript the population expresses. The cells counted
are those given by `--cell_list` (e.g. the called cells, or one cluster's barcodes as written by
`util/sc/partition_bam_by_cell_cluster.py`); barcodes outside it are empty droplets or ambient signal,
and ambient RNA spread across many droplets would otherwise imitate prevalence. The bar is an
absolute cell count rather than a fraction of the cells present, because a fraction makes the
same model pass in a small cluster and fail in a large one. Monoexonic models containing a
reference model are exempt, and bulk input is unaffected because its read names carry no cell
barcode.

When one isoform is fully contained within another (identical splicing but shorter terminal
exons), collapsing decisions depend on boundary annotations and relative expression. Contained
isoforms lacking both TSS and PolyA annotations are automatically removed as likely degradation
products. Contained isoforms lacking TSS but sharing the same PolyA site with their containing
isoform are removed as redundant 5' truncations. For contained isoforms with distinct boundary
annotations, those representing less than 20% of the combined expression of both isoforms are
removed as probable incomplete transcripts rather than genuine alternative termini.
Importantly, contained isoforms with distinct TSS or PolyA boundaries that exceed this
expression threshold are retained as separate isoforms, enabling the discovery of biologically
meaningful alternative transcription start sites and polyadenylation sites that produce
overlapping but functionally distinct transcript variants. The 20% rule also applies to an
isoform that overlaps a longer one compatibly and extends slightly past its end, but not to one
with an intron that the longer isoform lacks.

Isoforms with 3' termini within 10 bp of genomic A-rich sequences (≥7 consecutive adenines) are
flagged as potentially internally primed—artifacts from oligo-dT priming within transcripts
rather than at genuine polyA tails. Flagged monoexonic isoforms are removed unless they have a called
TSS or match known 3' ends from a provided reference annotation.

Internal priming is checked at two stages. During PolyA-site identification a read-derived
candidate whose downstream genome is itself A-rich is vetoed before it can become a graph
vertex, in the spliced and the monoexonic graph alike (`reject_internally_primed_polyA_sites`, default
`always`; `spliced_only` leaves the monoexonic graph's sites to the transcript-level step described
above, which annotates every emitted 3' end). At either stage a read-derived candidate is spared when the
reference annotation independently calls a 3' end at that position, since independent evidence of
cleavage outranks genomic context. A candidate with a polyadenylation signal upstream is also spared when
it is the dominant 3' end of its graph component; in the monoexonic graph, whose components are patches of
unspliced coverage rather than genes, it must dominate the PolyA sites of the overlapping spliced isoforms
as well (`SE_graph_primed_polyA_vs_spliced_sites`).

With primed sites gone, a monoexonic isoform may have only one called end. One with a PolyA site and no TSS
starts at the 5' end of the longest read ending at that site (`SE_model_open_start_from_longest_read`), so a
single read always runs its whole length; stray long reads are passed over, as at least
`SE_model_trim_min_depth_frac` (default 5%) of the reads ending at the site must reach the start. In a
reference-guided run the annotated 5' end of a single-exon transcript ending at the same site is used when
it lies further out and some read ending at the site reaches it. The most
common read start is not used: 5' truncated reads pile up next to the site they were primed from. Since the
reads all end at one site they are not tiling a long span, and such an isoform is exempt from
`min_monoexonic_adjusted_TPM_ratio`. One with only a TSS is cut where the depth of its reads, walking from the
TSS, falls below the same fraction of its peak. What
a novel monoexonic isoform must show (`SE_model_require_end_evidence`) depends on which ends were called:

- A TSS and a PolyA site or polyadenylation signal: nothing more, unless a well-supported spliced isoform
  starts at the same place; then it needs the signal, or most of the reads reaching its 3' end must stop
  there. An isoform with both sites called also skips the two read-agreement filters above.
- A TSS only: at least `SE_model_min_cap_frac_TSS_only` (default 40%) of the informative reads starting there
  carry the cap signature, and no well-supported spliced isoform starts at the same place. In a library
  without the cap signature a TSS alone is therefore not enough.
- A 3' end only: at least `SE_model_min_share_ending` (default 50%) of the reads reaching the end stop there,
  and the isoform is not simply the last exon of a spliced isoform or a piece of its intron, the latter
  unless a polyadenylation signal lies upstream.
- A 3' end that was spared the internal-priming check for its polyadenylation signal: a TSS as well.

In the spliced graph a vetoed candidate is also spared when a polyadenylation signal
(`polyA_signal_motifs`, by default AATAAA or ATTAAA, within `polyA_signal_window`, by default
-40 to -10 nt) lies upstream and the site is the dominant 3' end of its gene. The site is kept
provisionally at identification; once the graph's components are known it stays only if it has
the most read support of any PolyA site in its component and at least
`polyA_IP_veto_spare_PAS_min_dominance` (default 5) times the support of the best site there that
was not spared this way. This keeps the main 3' end of a highly expressed gene whose genuine
cleavage site lies in A-rich sequence, which the veto alone would replace by a rare read-through
form, while chance PAS hexamers upstream of internal-priming stacks inside genes stay vetoed.
`polyA_IP_veto_spare_PAS_dominant = false` turns this off. A model ending at such a site keeps its
`InternalPriming "True"` attribute (the genome downstream is A-rich) and also carries
`PolyA_IP_spared "PAS_dominant"`; the internal-priming filters never delete a model with that
attribute, and `merge_LRAA_GTFs.py` gives it to a merged model ending at the same base.

Novel isoforms (those not matching reference annotation) must be supported by at least 2
uniquely assigned reads.

### Reference models in reference-guided runs (v0.50.0)

Which models count as reference models, and so may be kept below the expression thresholds
above, is decided by the reference structure itself rather than by where a model's ends lie.

- Spliced models, isoform-fraction filter: a model is kept as a reference model when its intron
  chain is exactly a reference intron chain (wherever its 5' and 3' ends are), it is the last
  model of its gene still carrying that chain (the filter removes the weakest first, so terminal
  variants of the chain go before it), and at least `ref_splice_pattern_reprieve_min_FSM_reads`
  (default 1) reads of the full BAM carry exactly that chain. Those reads are counted once per
  work unit before filtering, with quantification's read filters and intron convention, and
  before coverage normalization; a read that also fits another isoform counts. A reference chain
  that no read carries is not kept on the annotation alone. Up to v0.49.0 a spliced model was
  kept when its path contained a whole reference transcript's path, which an end moved by the
  5' end rule (v0.48.0) could break. At the minimum-length filter, which runs before the
  known/novel call, spliced models are still judged by containment.
- Single-exon models (minimum-length, monoexonic and isoform-fraction filters): a model is a
  reference model when it is `ref_supported`: on its strand, it and a reference single-exon
  transcript each have at least `ref_supported_monoexonic_min_reciprocal_overlap` (default 0.8)
  of their length in the overlap. Lying within an exon of a multi-exon reference transcript, or
  spanning one of its introns, is not reference support.
- Both rules keep the existing `ref_trans_filter_mode retain_expressed` requirement and are on by
  default (`ref_splice_pattern_reprieve`, `ref_supported_monoexonic`; set either to false with
  `--config_update` to restore the v0.49.0 rule). De novo runs have no reference chains, so
  nothing there is kept by either rule.

The guide can itself be an LRAA GTF (e.g. a run over part of a library guided by the whole
library's GTF). An LRAA model is built from reads, not annotated, so it stands for a
reference transcript only when the run that wrote it said so: GTF rows whose column 2 is `LRAA`
contribute as reference chains only when flagged `ref_splice_pattern "True"` (single-exon rows:
`ref_supported "True"`), and their `ref_FSM_reads` counts (the guiding run's reads) are used in
place of a scan of the run's own BAM. A novel model of the guiding run is therefore novel in the
guided run too, and faces the novel-isoform read requirements there. An LRAA GTF without these
attributes (written before v0.50.0) is refused as a guide by discovery runs (at startup, before
any work begins) and by `merge_LRAA_GTFs.py`; quantification-only runs accept any GTF. To use such a GTF anyway, set
`allow_unflagged_LRAA_guide` to true (via `--config_update`), which treats all of its models as
reference models, as earlier versions did, or regenerate it with v0.50.0.

## Isoform Terminal Exon Boundary Refinement

For isoforms lacking explicit TSS or PolyA annotation, corresponding terminal exon boundaries
are refined using the empirical distribution of read end positions within terminal exons of
supported isoforms. Terminal exon coordinates are adjusted using the following percentiles: the
10th percentile of read positions for the left boundary and the 90th percentile for the right
boundary. A minimum of 7 reads must terminate in a terminal exon for percentile-based
adjustment to proceed; if insufficient reads are available, the method uses the extreme
(minimum/maximum) observed positions of isoform-supported reads.

## Gene Assignment

Reconstructed isoforms are assigned to gene loci using a two-stage clustering approach.
Initially, isoforms are grouped by genomic overlap: transcripts sharing exonic overlap (≥1 bp)
are merged into preliminary gene components. Within each initial overlap component, Leiden
community detection is applied to further refine gene assignments. A binary graph is
constructed where transcripts are nodes and edges connect transcript pairs satisfying the
overlap thresholds: overlap length must be ≥50% of the shorter transcript and ≥20% of the
longer transcript. Leiden clustering is performed with a resolution parameter of 0.2. For
extremely large components (>1500 transcripts), Leiden is bypassed and a computationally
efficient union-find algorithm is applied instead to define connected components based on the
minimum isoform pairwise overlap criteria. This two-stage approach partitions the overlap graph
into tightly connected subgraphs (communities) ideally representing distinct genes where
isoforms share overlapping exons. Transcripts within the same partition or community are
assigned shared gene identifiers.

## Read-to-Isoform Assignment

To quantify isoforms, labeled read paths must be assigned to compatible isoforms. Recall that
reads sharing identical splice structure (the same ordered sequence of splice-graph nodes) are
aggregated into a single labeled read path with an associated read count—this aggregation,
performed during Labeled Read Path Graph construction, enables efficient assignment by
evaluating each unique splice pattern once rather than processing individual reads redundantly.
Isoforms (reconstructed or provided as reference annotations) are similarly assigned labeled
paths through the splice graph based on their structure representation within the splice graph.
Each labeled read path is compared against each isoform's labeled read path to establish
compatibility. Assignment proceeds through a cascading hierarchy of stringency levels,
attempting the most stringent criteria first and progressively relaxing constraints until a
compatible isoform is identified.

When transcriptome rescue is enabled in quantification-only mode, this compatibility cascade is
applied after rescued reads have been converted into graph-compatible node paths. Rescue
therefore augments the same evidence model used for native genomic assignments, rather than
introducing an independent transcript-level counting scheme.

Before compatibility testing, LRAA now performs a constrained terminal-boundary snapping step
on read paths during mapping to the splice graph. If a read terminus lies near an existing
terminal feature node (TSS or PolyA, strand-aware), and the corresponding read soft-clipping is
within configured limits (`max_soft_clip_at_TSS` or `max_soft_clip_at_PolyA`), the feature can
be attached to the read path if splice-graph adjacency is valid. Nearby feature candidates are
searched within half of the configured alternative-site window
(`max_dist_between_alt_TSS_sites/2` or `max_dist_between_alt_polyA_sites/2`) and prioritized by
nearest distance, then by higher read support. This behavior is applied to read-path mapping
only, not transcript-path mapping.

The assignment cascade operates in two phases reflecting HiFi and non-HiFi data
characteristics. HiFi-style assignment (Phase 1) leverages high-accuracy boundary information
by requiring TSS and PolyA nodes to match when present. If no assignment is made under HiFi
rules, the algorithm falls back to non-HiFi-style assignment (Phase 2), trimming boundary nodes
entirely to accommodate reads lacking reliable terminal information. Within each phase,
multiple compatibility tests are applied in order of decreasing stringency:

**Phase 1: HiFi-style assignment (TSS/PolyA boundaries respected)**
1. *Exact match with boundary anchoring*: Read path exactly matches isoform path end-to-end. If
   read or isoform begins/ends with TSS or PolyA nodes, boundaries must match precisely.
2. *Compatible and contained with boundary anchoring*: Read path is fully contained within
   isoform path as a consecutive segment. Boundaries must match when present.
3. *Introns contained with boundary anchoring*: All read introns appear in isoform in the same
   order within the read's genomic span, with no extra isoform introns intervening, and ≥75%
   read overlap with isoform structure. Boundaries must match when present.
4. *Compatible overlap with boundary anchoring*: Read and isoform are compatible (no
   conflicting introns) across their overlapping region with no gaps in the overlap, and ≥75%
   read coverage. Boundaries must match when present.
5. *Compatible overlap without boundary anchoring*: Same as above, but TSS/PolyA boundaries
   need not match even if present.

**Phase 2: Non-HiFi-style assignment (TSS/PolyA boundaries ignored)** If no assignment is made
in Phase 1, TSS and PolyA nodes are trimmed from both read and isoform paths, and compatibility
tests are applied without boundary constraints:
6. *Exact match*: Trimmed paths match exactly.
7. *Compatible and contained*: Trimmed read path fully contained in isoform as a consecutive
   segment.
8. *Introns contained*: All read introns appear in isoform in the same order within the read's
   genomic span, with no extra isoform introns intervening, and ≥75% read overlap with isoform
   structure.
9. *Compatible overlap*: Read and isoform are compatible (no conflicting introns) across their
   overlapping region with no gaps in the overlap, and ≥75% read coverage.

For labeled read paths compatible with multiple isoforms, assignment ambiguity is resolved
probabilistically using relative expression levels estimated via expectation-maximization
(described below). Labeled read paths are additionally weighted by their 3' end proximity to
isoform 3' termini to account for alternative polyadenylation, with weights decreasing linearly
as genomic distance increases.

## Isoform Quantification

Isoform abundances are estimated using an expectation-maximization (EM) algorithm that resolves
ambiguous read assignments. Read-isoform compatibility follows the cascade described in
`Read-to-Isoform Assignment`: the read's labeled path must agree with the isoform's exon-intron
structure, with exact matches attempted first and progressively relaxed overlap tests (≥75%
coverage) applied when needed. Reads are additionally weighted by their 3' end proximity to
isoform 3' termini to account for alternative polyadenylation. For a read compatible with
multiple isoforms, the weight assigned to each isoform index $$i$$ is proportional to $$1 - d_i
/ D$$, where $$d_i$$ is the genomic distance between the read's 3' end and isoform $$i$$'s 3'
terminus, and $$D$$ is the sum of distances across all compatible isoforms; explicitly,
$$w_{ri} = 1 - d_i / D$$. This linear weighting scheme prioritizes isoforms whose 3' ends align
more closely with the read's observed termination point. When the `--oversimplify` option is
active for selected contigs, this EM stage is bypassed and reads are instead assigned to the
single transcript with the greatest exonic base-pair overlap.

If transcriptome rescue is enabled, rescued read paths are merged into the read-path evidence
set before the first and only EM run. Thus, EM sees native genomic assignments and rescued
assignments jointly from the outset.

Let $$\mathbf{p} = (p_1, \ldots, p_K)$$ be the isoform proportions for gene $$g$$ (where
$$\sum_{i=1}^K p_i = 1$$), and let $$R_g$$ be the set of read compatibility classes (RCCs)
assigned to gene $$g$$. Each RCC $$r \in R_g$$ corresponds to a unique labeled read path and
aggregates $$n_r$$ individual reads sharing that structure. The likelihood of observing RCC
$$r$$ is:
$$P(r \mid \mathbf{p}) = \sum_{i: C_{ri}=1} p_i \cdot w_{ri}$$
where $$C_{ri} \in \{0,1\}$$ indicates compatibility between RCC $$r$$ and isoform $$i$$. To
regularize low-support isoforms, a Dirichlet prior with base concentration $$\alpha = 0.01$$ is
applied, with per-isoform prior mass scaled by the ambiguous RCC support assigned to that
isoform (see below).

In the expectation step, posterior probabilities (responsibilities) are computed per RCC:
$$\gamma_{ri} = \frac{p_i \cdot w_{ri}}{\sum_{j: C_{rj}=1} p_j \cdot w_{rj}}$$

In the maximization step, isoform proportions are updated with Dirichlet smoothing that scales
the prior by the amount of ambiguous RCC support assigned to each isoform. Let $$A_i$$ be the
total read count summed across RCCs that map to more than one isoform but include isoform
$$i$$; then the effective prior mass is $$\alpha_i = \alpha \cdot A_i$$. The update becomes
$$p_i \leftarrow \frac{\sum_{r \in R_g} \gamma_{ri} \cdot n_r + \alpha_i}{\sum_{j=1}^K \left(\sum_{r \in R_g} \gamma_{rj} \cdot n_r + \alpha_j\right)}$$
where $$n_r$$ is the total read count represented by RCC $$r$$ and $$\alpha_i = 0$$ when
isoform $$i$$ has no ambiguous RCC support.

Iteration continues until the Euclidean norm of the change between consecutive
isoform-proportion vectors falls below $$10^{-6}$$ or maximum iterations are reached (250 for
final quantification and quantification-only mode, 1000 during assembly). From the final
proportions, total fractional read counts, isoform fractions, and TPM are computed.

A read is UNIQUE to an isoform when that isoform is the only one it can be assigned to.
The EM writes an assignment entry for every structurally compatible transcript, including
ones holding zero mass at the current proportions, so membership in exactly one such map
is the criterion, and it is the same one everywhere: the reported `uniq_reads` and
`unique_gene_read_fraction` columns, the novel-isoform read floor, and
`frac_gene_unique_reads` during filtering. No fractional threshold participates. Earlier
revisions instead asked whether the EM had allocated a read's mass to one isoform --
$$1.0$$ for reporting (`unique_read_report_min_frac`, since removed) and $$0.9995$$ for
filtering -- which is a different question: a read compatible with two isoforms reaches
either bound whenever its competitor holds no mass, and was then reported as unique
although another isoform could equally have explained it. `unique_read_filter_min_frac`
survives only to record how far that older criterion diverges from this one, as the
`near_unique` and `effectively_unique` columns of the filter-decision log.

`uniq_FSM_reads` counts the subset of an isoform's unique reads whose intron chain is
EXACTLY the isoform's -- not a prefix, not a subset, not merely compatible -- so it is
direct evidence for the whole structure rather than for a locus. It can never exceed
`uniq_reads`, and a monoexonic model reports zero because it has no chain to match. The
read-tracking file carries both properties per row, as `is_unique` and `is_FSM`, so both
expression columns are recomputable from it: `uniq_reads` counts rows with `is_unique`
set and `uniq_FSM_reads` those with both. Uniqueness is recorded explicitly rather than
inferred from the number of rows a read produces, because that inference does not hold on
every path -- the `--oversimplify` writers break a best-overlap tie at random and emit a
single row for a read that several isoforms could equally have taken, and that read is
correctly excluded from `uniq_reads`.

`splice_compat_contained` and `splice_contained_by` are diagnostics emitted only under
`--debug`; without it the containment relationships are not computed at all.

In the final expression report, TPM is normalized over the final reported transcripts;
the separate `RPM_total_reads` column scales against `num_total_reads`, the count of
genome-mapped reads in the input BAM. That count excludes unmapped, secondary, and
supplementary records (`samtools view -c -F 0x904`, `LRAA:5137-5163`), so each aligned read
contributes once. It is taken from the input BAM itself, so neither it nor any absolute
expression threshold derived from it moves when a later filter — the intron-length discard at
the strand split, for instance — removes an alignment from splice-graph evidence.
