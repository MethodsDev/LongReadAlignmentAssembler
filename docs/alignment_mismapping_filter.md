# Whole-genome alignment-mismapping filter (v0.40.0)

Added 2026-09-24 on branch `devel`. ON BY DEFAULT. This document describes what
the filter removes, why it is safe, where it runs, and how to tune or disable it.
Measured results below are marked MEASURED; the corpus is the ONT cDNA Sequin
spike-in depth series (`chrIS`) and the PacBio/simulated benchmark corpora
(SIRVs, mouse, arabidopsis).

## What it removes

Some assembled isoforms are not transcripts: they are **alignment/strand
mismapping artifacts of a much-higher-expressed transcript**. Two forms dominate
in de novo / reference-free output:

- **Wrong-strand near-mirrors.** On unstranded/ambiguous data, a minority of a
  gene's reads get a cryptic canonical splice on the OPPOSITE strand a few bp
  from the real junction (the motif is genuinely GT-AG on the other strand at a
  shifted position, so it is not a motif violation). At depth, enough such reads
  accumulate for LRAA to assemble opposite-strand models that shadow the real
  gene. MEASURED (ONT Sequin, depth 2M): gffcompare labels 86 antisense
  exon-overlap (`x`) + 25 antisense intron-match (`s`) such models; they grow
  ~6x with depth (19 at 150k → 111 at 2M) while StringTie3/IsoQuant produce
  essentially none. v0.39.0's `ts` tag fix reduced this but does not remove it
  at depth.

- **Run-ons and chimeras.** 2-exon models with a single spurious long intron
  (MEASURED: up to ~106 kb, spanning genes), and same-strand mismappings, whose
  cDNA is near-identical to a real, higher-expressed transcript elsewhere.

All of these carry a small minority of the source transcript's reads (MEASURED
Sequin 2M: median ~0.01% of the opposing sense gene). Removing them and
renormalizing changes ~0.07% of the library (MEASURED) — negligible, which is
why the quant is repaired by row removal rather than requantification.

## The two detectors (unioned)

A model is removed if EITHER detector flags it.

### 1. MIRROR (coordinate; needs no cDNA)

A multi-exon model `M` is flagged when there is an opposite-strand model `N` with:

- exonic base overlap `>= mismap_min_base_overlap` (default 0.5), and
- EVERY internal splice site of `M` within `mismap_junction_tolerance` bp
  (default 20) of an exon boundary of `N`, and
- `expr(M) < mismap_max_expr_fraction * expr(N)` (default 1%), taking the
  highest-expressed qualifying `N`.

Catches the wrong-strand `s` near-mirrors. MEASURED: 0 real transcripts removed
on SIRVs (all 12, incl. E2), mouse, arabidopsis, because a genuine antisense
isoform has its OWN splice structure (its sites do not sit on the sense gene's
boundaries), and on PacBio HiFi there are no cryptic-strand reads to build such
a model in the first place.

### 2. SEQUENCE (minimap2 cDNA all-vs-all)

Spliced cDNA is extracted for every model (from the genome fasta) and aligned
all-vs-all with minimap2 (`-x map-ont`; identity from the PAF `de` tag). A model
`M` is flagged when its best hit to a **different-gene** model `N` is:

- `>= mismap_min_seq_identity` % identity (default 99) over
  `>= mismap_min_seq_coverage` of `M`'s length (default 0.85, merged over HSPs),
  and
- `expr(M) < mismap_max_expr_fraction * expr(N)`.

Catches the `x` run-ons, chimeras, and same-strand mismappings.

Two design points that make this both effective and safe:

- **minimap2 (nucleotide), not diamond.** The artifacts are the reverse
  complement of a coding transcript; a translated/protein search (diamond,
  blastx) has no matching ORF and would MISS them.
- **The cross-gene requirement is load-bearing.** A genuine MINOR isoform is
  also near-identical and lower-expression than its gene's dominant isoform, but
  that match is SAME-gene and excluded. Only a mismapping matches a DIFFERENT
  highly-expressed gene. MEASURED: paralog exposure is confined to the
  low-expression tail by the `<1%` gate — on mouse the net effect is F1-positive
  at every identity threshold, and raising `mismap_min_seq_identity` toward 100
  cuts it further (paralogs have diverged; a mismapping is ~100% identical).

## Why no requant

The `<1%` gate guarantees what is removed is tiny (MEASURED: 0.0736% of reads on
Sequin 2M; 65,236 of 95.7 M tracking rows on PBMC v0.54.0 ref-guided). The filter
therefore corrects the outputs directly instead of re-quantifying.

### Read tracking (`mismap_resplit_tracking`, default on)

When the run's read tracking is available (always in `LRAA`; in the WDL the task
is given the merged tracking), it is corrected first
(`pylib/MismapTrackingResplit.py`). A "read" is one `(mp_id, read_name)` pair, the
unit both quant writers emit one read's rows for:

- every row of a removed isoform is dropped;
- a read that also has rows on surviving isoforms is **re-split**: its surviving
  `frac_assigned` values are rescaled to sum to the read's previous total. If
  the survivors held no mass, the total is split equally over them (counted
  separately in the log);
- a read with rows only on removed isoforms becomes **unassigned** (no rows);
- `is_unique` is recomputed for re-split reads (one surviving row = unique).

Reads are only moved among the isoforms they were already compatible with; none
is sent to the gene the filter blames (a mirror read carries a wrong-strand
splice). The gene-body sidecar (`gene_body_counts`) gets the same correction on
its `source=isoform` rows; a read made unassigned loses those rows and is not
re-placed by the gene-body rules (that needs the alignment).
A gene whose every isoform the filter removed also loses its gene-body rows of every
other source (the intronic and unassigned placements), so it is in no gene-body
matrix (`gene_full`, spliced, unspliced, ambiguous) either; a read such a row shared
with another gene keeps its total on that gene.

The tracking is streamed in two passes (pass 1 finds the affected reads and sums
`frac_assigned` per isoform; pass 2 copies everything else verbatim). Affected
reads' rows are rewritten at the end of the file; nothing downstream depends on
row order.

### quant.expr

- removed rows are dropped;
- for every gene with a removed isoform or an isoform that gained re-split reads,
  the rows are recomputed from the corrected tracking the way the streaming quant
  writer derives them: `all_reads` = sum of `frac_assigned`; `uniq_reads` /
  `uniq_FSM_reads` gain the reads that became unique; `isoform_fraction` and
  `unique_gene_read_fraction` over the gene's new total; `RPM_total_reads` moves
  with `all_reads` (`num_total_reads` from the run, or back-derived from the
  file by the standalone util); `has_FSM_read` cannot change;
- `TPM` = `all_reads` / sum of `all_reads` * 1e6 over the file, as the merge
  computes it.

When a quant.expr row's `all_reads` is not the tracking sum (`--no_stream_reads`
with coverage normalization weights a multipath by its read weight), the change
is applied as a delta on the printed value and the log counts those rows.

With `mismap_resplit_tracking` false, or no tracking, the old rewrite applies:
drop the rows, renormalize TPM, recompute the two fractions for genes that lost a
member.

## Where it runs

It is a WHOLE-GENOME, POST-MERGE stage. It requires the merged genome-wide model
set (the mirror partner or the sequence match can be anywhere), so it cannot run
per chunk.

### Direct `LRAA` (no WDL)

`LRAA` runs it in-process at the top level, after the per-contig models are
merged into `<prefix>.gtf` + `<prefix>.quant.expr`, before BED and splice
collapse. It rewrites both files in place and writes
`<prefix>.gtf.mismapping_filter.log`. A chunk worker (`LRAA --no_chunk` with the
worker env set) NEVER runs it on its slice; the chunked top level runs it once.
Disable with `--no_filter_mismappings`. No-op under `--quant_only`.

### WDL (`WDL/LRAA.wdl`)

Every per-shard `LRAA_runner` passes `--no_filter_mismappings`, and the workflow
runs the filter ONCE as a dedicated task, `alignment_mismapping_filter`, on the
merged genome-wide gtf + quant (whichever of the three scattering arms produced
them), before `splice_pattern_collapse`. Its filtered gtf/quant become the
`mergedGTF`/`mergedQuantExpr` outputs; the removal log is `mismappingFilterLog`.
Toggle with the workflow input `filter_mismappings` (default true).

The task also takes the merged tracking (and gene-body sidecar) and its
corrected copies become `mergedQuantTracking` / `mergedGeneBodyTracking`; its
`mismap_*` config keys come from `config_update_json`. When the filter runs and
`build_sc_sparse_shards` is set, the per-contig single-cell shard matrices are
built AFTER the filter (`sc_shard_sparse_filtered`), each from its shard
tracking corrected with `util/apply_mismapping_filter_to_tracking.py` and the
filter log; a read's rows all lie in one contig shard, so this equals the merged
correction. They cannot be fixed at the matrix merge: shard matrices are cell x
isoform sums, so a re-split read is no longer visible there. Without the filter
(quant-only, or `filter_mismappings` false) they stay inside the contig scatter.

```
 merge (by_chunk | by_chromosome | off)
        └─ merged whole-genome gtf + quant.expr
              └─ alignment_mismapping_filter  (gtf + quant + genome
                    → filtered gtf + filtered quant.expr + log)
                    └─ splice_pattern_collapse → outputs
```

### Oversimplify contigs are exempt (v0.42.0)

Models on `--oversimplify` contigs (e.g. chrM) are carried forward from the
reference whatever the reads did, so the filter never removes them. Before this
exemption the filter's coverage dependence made sparsely and densely covered
inputs of a merge lose different chrM models (the per-cluster runs of the former
cluster-guided single-cell pipeline), and the merge refused the disagreeing record sets. The
standalone util and the WDL task take `--oversimplify` / `oversimplify` for this.

## Configuration (`pylib/LRAA_Globals.py`)

| key | default | meaning |
|---|---|---|
| `filter_mismappings` | `True` | master switch (`--no_filter_mismappings` sets False) |
| `mismap_min_seq_identity` | `99.0` | % identity of the cDNA-vs-cDNA match |
| `mismap_min_seq_coverage` | `0.85` | fraction of the query cDNA the match must cover |
| `mismap_max_expr_fraction` | `0.01` | remove only if expr < this fraction of the match's expr |
| `mismap_junction_tolerance` | `20` | bp tolerance, mirror splice site vs opp-strand boundary |
| `mismap_min_base_overlap` | `0.5` | mirror: min exonic base-overlap fraction |
| `mismap_resplit_tracking` | `True` | also correct the read tracking (and gene-body sidecar) and recompute quant.expr from it |

The standalone util exposes the same as `--min_seq_identity`,
`--min_seq_coverage`, `--max_expr_fraction`, `--junction_tolerance`,
`--min_base_overlap`.

## Components

- `pylib/AlignmentMismappingFilter.py` — the detectors and the gtf/quant rewrite.
- `pylib/MismapTrackingResplit.py` — the tracking / gene-body correction and the
  quant.expr recompute (stdlib only).
- `util/apply_mismapping_filter_to_tracking.py` — the tracking correction alone,
  from a filter log (single-cell shard matrices).
- `util/filter_LRAA_isoforms_by_mismapping.py` — standalone CLI (the WDL task
  runs this): `--gtf --quant_expr --genome --output_gtf --output_quant_expr`,
  optionally `--quant_tracking/--output_quant_tracking`,
  `--gene_body_tracking/--output_gene_body_tracking`, `--config_update`,
  `--num_total_reads`.
- `LRAA` — `--no_filter_mismappings`; `_maybe_filter_mismappings` called
  post-merge in `_run_jobs_schedule_and_merge` (top level only) and
  `_run_chunked_mode`.
- `WDL/LRAA.wdl` — `filter_mismappings` input, `alignment_mismapping_filter`
  task; `WDL/subwdls/LRAA_runner.wdl` — `no_filter_mismappings` (default true).

## Validation (MEASURED)

Standalone on Sequin 2M (`chrIS`), defaults: 93 of 329 models removed = 76 of the
111 gffcompare-labeled antisense artifacts (`x`+`s`) plus 17 other artifacts, and
**0 of the 163 true-positive models**; filtered quant.expr sums to exactly 1e6.
Harmlessness on PacBio/sim: SIRVs (all 12, incl E2), mouse, arabidopsis remove 0
real transcripts with the mirror detector; the sequence detector's paralog
exposure is bounded by the `<1%` gate and net-F1-positive on mouse.

## Design history: rules tested and rejected (2026-09-23)

Before v0.40.0, three simpler "antisense filter" rules were scored offline by
re-scoring the v0.39.0 de novo benchmark GTFs (SIRVs, mouse and arabidopsis
simulations, cell lines). None improved identification F1:

- **Relative abundance alone** (remove an antisense model below 1% of the
  opposite-strand gene). Net harmful: it removed about 40 real chains per
  artifact. Real antisense isoforms (SIRV E2, simulations) are often below 1%,
  while the artifacts on those corpora sat above it, so no threshold on this
  axis helps. This is why expression is only ever a gate on top of a structural
  or sequence match, never a rule on its own.
- **Exon-footprint mirror without junction concordance** (high exon overlap with
  an opposite-strand model at low read fraction). Safer, since real antisense
  has its own splice structure, but still about 20 real for 1 artifact on the
  simulations, because real overlapping antisense gene pairs share exon
  footprint. Adding the requirement that EVERY splice site sit within 20 bp of
  the partner's exon boundaries is what made the MIRROR detector harmless.
- **Exact wrong-strand intron-chain duplicate.** Zero cases on any corpus: the
  artifact is not the same intron relabelled but a cryptic canonical splice a
  few bp away on the other strand (median shift 4 bp, max 15 bp on Sequin `s`
  models; 53 of 56 sites within 10 bp). Hence the 20 bp tolerance.

The Sequin ONT spike-ins (no true antisense) then supplied a labelled artifact
set. Read-level checks showed the `x` run-on reads are the resident gene's own
sense-oriented, uniquely mapped (MAPQ 60), spliced reads that minimap2 spliced on
the opposite strand at a novel cryptic canonical site: not contamination, not
genomic DNA, not ligation chimeras (about 0.5% supplementary alignments). The
read-level cryptic opposite-strand splice rate is not specific to cDNA (it was
higher in direct RNA at matched depth), so the artifact is a general
splice-aligner plus depth effect. The mirror rule caught 25 of 25 `s` models
but only 9 of 86 `x` models, because run-ons use new splice sites rather than
the sense gene's boundaries; a blastn check showed both classes are
near-identical copies (`s` median 99.0% identity at full coverage, `x` 100% at
0.85) of an isoform with far higher expression (median ratio 0.0014 and
0.0004), whereas real isoforms with similar matches are far MORE expressed than
their match (median 203x). That became the SEQUENCE detector. Two variants were
rejected along the way: restricting it to antisense matches (on mouse it flagged
8, 7 of them real; mismapping artifacts there are mostly same-strand), and
identity 95-98% (more paralog exposure on a real genome; 99% kept the mouse
F1 gain while losing fewer paralogs).

## Real-data benchmark (v0.40.0, 2026-09-24)

LRAA v0.40.0 de novo on whole GRCh38, filtered vs the same run with
`--no_filter_mismappings`, scored by the paper benchmark:

| sample | platform | models removed | effect |
|---|---|---|---|
| BT474 | PacBio HiFi | 35 of 87,707 (0.04%) | intron-chain TP -2, FP -3; F1 unchanged. Both TP losses are same-strand near-identical (>=99.6%) copies below 1% relative expression, the sequence detector's paralog cost |
| SG-NEx MCF7 | ONT cDNA | 74 of 31,081 (0.24%) | TP 0 lost, FP -51; novel FDR 0.274 -> 0.271 |
| SG-NEx A549 | ONT cDNA | 154 (0.43%), de novo and ref-guided | about -127 FP in each regime, known TPR unchanged |
| SIRVs x12 (incl. E2), MORF PacBio + ONT | both | 0 in all 28 runs (de novo and ref-guided) | identical scores |

Nearly all ONT removals came from the SEQUENCE detector (MCF7: 72 sequence, 1
mirror, 1 both). The filter is self-gating: on clean HiFi data there are few
artifacts for it to find, so no platform switch is needed.
