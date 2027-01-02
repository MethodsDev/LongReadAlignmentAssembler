# Differential usage across single-cell clusters, both levels: TSS / PolyA sites (site first) and
# splice patterns. An execution test on seven PBMC genes (see README.md for the walk-through and
# the method).
#
#   make test     run both pipelines on data/ and check the expected switches
#   make test_string_labels
#                 rerun it with the clusters named C0..C13 instead of 0..13 and check, once the
#                 names are mapped back, that every table and call is the same (see
#                 check_string_labels.py)
#   make test_chunk_ids
#                 rebuild the read tracks from models named as a chunked run names them
#                 (chunk_03@t:...) and check that they are the same (see check_chunk_ids.py)
#   make figures  also draw the showcase events' read-track figures (R tidyverse, cowplot)
#   make clean
#
# Needs python3 with pysam, numpy, scipy, pandas; R with DEXSeq, stageR, data.table,
# argparse, BiocParallel, Matrix (the sc image). Part of testing/single_cells' `make test`.

SHELL      := /bin/bash
.SHELLFLAGS := -o pipefail -c
LRAA_HOME  ?= $(abspath ../../..)
UTIL       := $(LRAA_HOME)/util/sc/site_usage
CPU        ?= 2

D          := data
P          := test
DEX        := $(P).dexseq
KINDS      := TSS PolyA
EVENTS     := $(foreach k,$(KINDS),$(DEX).$(k).events.tsv)

.PHONY: test test_string_labels test_chunk_ids test_wdls figures clean
.DELETE_ON_ERROR:
.SECONDARY:

test: read_tracks/manifest.tsv $(DEX).site_pairs.splicing.final.tsv $(DEX).SplicePattern.events.isoforms.tsv
	python3 check_results.py --prefix $(P)

# 1. site table: LRAA's sites, assigned to genes
$(P).sites.tsv: $(D)/sites.TSS.bed $(D)/sites.PolyA.bed $(UTIL)/prep_site_table.py
	python3 $(UTIL)/prep_site_table.py --TSS_bed $(D)/sites.TSS.bed --PolyA_bed $(D)/sites.PolyA.bed \
		--window_TSS 25 --gtf $(D)/models.gtf --gene_trans_map $(D)/gene_trans_map.tsv \
		--output $@ --gene_spans_output $(P).gene_spans.tsv

# 2. per-cell read support with LRAA's site-support rules
support/$(P).TSS-sparseM/matrix.mtx.gz: $(D)/sites.TSS.bed $(D)/sites.PolyA.bed $(D)/reads.bam \
		$(LRAA_HOME)/util/sc/site_read_support_to_sparse_matrix.py
	mkdir -p support
	python3 $(LRAA_HOME)/util/sc/site_read_support_to_sparse_matrix.py --bam $(D)/reads.bam \
		--TSS_bed $(D)/sites.TSS.bed --PolyA_bed $(D)/sites.PolyA.bed --cell_clusters $(D)/cell_clusters.tsv \
		--HiFi --CPU $(CPU) --output_prefix support/$(P)

# 3. into the layout the test reads
$(P).site_counts.mtx.gz: $(P).sites.tsv support/$(P).TSS-sparseM/matrix.mtx.gz $(UTIL)/site_counts_from_lraa_support.py
	python3 $(UTIL)/site_counts_from_lraa_support.py --sites $< --support_prefix support/$(P) \
		--cell_clusters $(D)/cell_clusters.tsv --output_prefix $(P)

# 4. DEXSeq on pseudo-replicates, per site kind
$(DEX).%.genes.tsv: $(P).site_counts.mtx.gz $(UTIL)/site_usage_dexseq.R
	Rscript $(UTIL)/site_usage_dexseq.R --counts_prefix $(P) --sites $(P).sites.tsv --kind $* \
		--cores $(CPU) --output_prefix $(DEX) 2>&1 | grep -v "converting counts to integer mode" | tee dexseq.$*.log
	test -s $(DEX).$*.pairwise.tsv.gz

# 5. pairwise switch events, annotated
$(DEX).%.events.tsv: $(DEX).%.genes.tsv $(UTIL)/annotate_site_usage_events.py
	python3 $(UTIL)/annotate_site_usage_events.py --dexseq_prefix $(DEX) --kind $* --sites $(P).sites.tsv \
		--gtf $(D)/models.gtf --cluster_quant_tar $(D)/cluster_quant.tar.gz \
		--site_cluster_counts support/$(P).$*.cluster_counts.tsv --output $@

# 6. alternative terminal usage vs switches coupled with alternative splicing, from the reads
$(DEX).site_pairs.splicing.tsv: $(EVENTS) $(UTIL)/classify_site_pairs_by_splicing.py
	python3 $(UTIL)/classify_site_pairs_by_splicing.py --events $(foreach k,$(KINDS),$(k)=$(DEX).$(k).events.tsv) \
		--sites $(P).sites.tsv --gene_spans $(P).gene_spans.tsv --bam $(D)/reads.bam \
		--cell_clusters $(D)/cell_clusters.tsv --HiFi --CPU $(CPU) --output $@

# 6b. the isoforms that describe each event, and the splicing class of pairs the reads leave undecided
# (the workflow's pooled final_quant_expr is the usual --quant; this test has only the per-cluster quants)
$(DEX).site_pairs.splicing.final.tsv: $(DEX).site_pairs.splicing.tsv $(UTIL)/site_events_to_isoforms.py
	python3 $(UTIL)/site_events_to_isoforms.py --splicing $< --sites $(P).sites.tsv \
		--cluster_quant_tar $(D)/cluster_quant.tar.gz --gtf $(D)/models.gtf --output $@ \
		--events $(foreach k,$(KINDS),$(k)=$(DEX).$(k).events.tsv) --events_output_prefix $(DEX)

# 7. showcase events and their read-track data
read_tracks/events.tsv: $(DEX).site_pairs.splicing.tsv $(UTIL)/select_showcase_events.py
	mkdir -p read_tracks
	python3 $(UTIL)/select_showcase_events.py --dexseq_prefix $(DEX) --splicing $< \
		--cell_clusters $(D)/cell_clusters.tsv --min_cluster_cells 50 --min_gene_reads 20 \
		--sites $(P).sites.tsv --gtf $(D)/models.gtf --cluster_quant_tar $(D)/cluster_quant.tar.gz --output $@

read_tracks/manifest.tsv: read_tracks/events.tsv $(UTIL)/build_site_event_read_tracks.py
	python3 $(UTIL)/build_site_event_read_tracks.py --events $< --sites $(P).sites.tsv --gtf $(D)/models.gtf \
		--cluster_quant_tar $(D)/cluster_quant.tar.gz --tracking $(D)/tracking.tsv.gz --bam $(D)/reads.bam \
		--cell_clusters $(D)/cell_clusters.tsv --max_reads 30 --outdir read_tracks

## ---- splice-pattern level

# the workflow's inputs for it, made as the workflow makes them (make_splice_pattern_inputs.py):
# the cells x splice patterns matrix with gene symbols (incl_gene_symbols_splice_pattern_sparse_tar_gz)
# and the models collapsed by splice pattern before gene symbols are added (final_splice_pattern_collapsed_gtf,
# bare hash ids)
SP_TGZ := $(P).withGeneSymbols.splice_pattern-sparseM.tar.gz
SP_GTF := $(P).splice_pattern_collapsed.gtf

$(SP_TGZ): $(D)/tracking.tsv.gz $(D)/gene_trans_map.tsv
	rm -rf sp_build && mkdir -p sp_build
	python3 $(LRAA_HOME)/util/sc/singlecell_tracking_to_sparse_matrix.py --tracking $(D)/tracking.tsv.gz \
		--output_prefix sp_build/$(P) > sp_build/build.log 2>&1
	python3 make_splice_pattern_inputs.py --symbols "sp_build/$(P)^splice_pattern-sparseM" $(D)/gene_trans_map.tsv $@

# (the collapse also writes site beds; they go to sp_build/, not over the test's own data/ beds)
$(SP_GTF): $(D)/models.gtf
	mkdir -p sp_build
	python3 make_splice_pattern_inputs.py --plain_gtf $(D)/models.gtf sp_build/models.plain.gtf
	python3 $(LRAA_HOME)/util/collapse_LRAA_GTF_by_splice_pattern.py --gtf sp_build/models.plain.gtf --output_gtf $@ \
		--TSS_bed sp_build/collapsed.TSS.bed --PolyA_bed sp_build/collapsed.PolyA.bed > sp_build/collapse.log 2>&1

# 1. per-cell counts per splice pattern (the page's commands)
$(P).SplicePattern.features.tsv: $(SP_TGZ) $(SP_GTF) $(UTIL)/feature_counts_from_sparse_matrix.py
	rm -rf sp_matrix && mkdir -p sp_matrix && tar xzf $(SP_TGZ) -C sp_matrix --strip-components 1
	python3 $(UTIL)/feature_counts_from_sparse_matrix.py --mode splice_pattern --sparseM_dir sp_matrix \
		--gene_transcript_splicehash $(D)/gene_trans_map.tsv --cell_clusters $(D)/cell_clusters.tsv --sp_gtf $(SP_GTF) \
		--output_prefix $(P).SplicePattern

# 2. DEXSeq on pseudo-replicates
$(DEX).SplicePattern.genes.tsv: $(P).SplicePattern.features.tsv $(UTIL)/site_usage_dexseq.R
	Rscript $(UTIL)/site_usage_dexseq.R --counts_prefix $(P).SplicePattern --sites $< \
		--kind SplicePattern --cores $(CPU) --output_prefix $(DEX) 2>&1 | grep -v "converting counts to integer mode" | tee dexseq.SplicePattern.log
	test -s $(DEX).SplicePattern.pairwise.tsv.gz

# 3. switch events
$(DEX).SplicePattern.events.tsv: $(DEX).SplicePattern.genes.tsv $(UTIL)/annotate_feature_usage_events.py
	python3 $(UTIL)/annotate_feature_usage_events.py --dexseq_prefix $(DEX) --kind SplicePattern \
		--features $(P).SplicePattern.features.tsv --library $(P).SplicePattern.cluster_library.tsv \
		--cluster_quant_tar $(D)/cluster_quant.tar.gz --output $@

# 4. the isoforms that carry each pattern (the page uses the pooled --quant)
$(DEX).SplicePattern.events.isoforms.tsv: $(DEX).SplicePattern.events.tsv $(UTIL)/splice_pattern_events_to_isoforms.py
	python3 $(UTIL)/splice_pattern_events_to_isoforms.py --events $< --features $(P).SplicePattern.features.tsv \
		--cluster_quant_tar $(D)/cluster_quant.tar.gz --gtf $(D)/models.gtf --output $@

# the same pipeline with string cluster labels (C0..C13: they sort as 0..13 do, so the cells are dealt
# into the same pseudo-replicates and the same calls must come out)
STR := string_labels
test_string_labels: test
	rm -rf $(STR) && mkdir -p $(STR)/data
	for f in $(D)/*; do ln -s ../../$$f $(STR)/data/; done
	rm $(STR)/data/cell_clusters.tsv $(STR)/data/cluster_quant.tar.gz
	python3 check_string_labels.py --relabel --data $(D) --outdir $(STR)/data
	cp make_splice_pattern_inputs.py $(STR)/
	$(MAKE) -C $(STR) -f ../Makefile LRAA_HOME=$(LRAA_HOME) CPU=$(CPU) read_tracks/manifest.tsv $(DEX).site_pairs.splicing.final.tsv \
		$(DEX).SplicePattern.events.isoforms.tsv
	python3 check_string_labels.py --compare --prefix $(P) --string_dir $(STR)

# the read-track tools on a chunked run's model ids (chunk_03@t:...), with a second chunk's reads under the
# same t:... ids, which must not be counted
CHK := read_tracks/chunk_ids
test_chunk_ids: test
	mkdir -p $(CHK)
	python3 check_chunk_ids.py --relabel --data $(D) --sites $(P).sites.tsv --events read_tracks/events.tsv --outdir $(CHK)/data
	python3 $(UTIL)/build_site_event_read_tracks.py --events $(CHK)/data/events.tsv --sites $(CHK)/data/sites.tsv \
		--gtf $(CHK)/data/models.gtf --cluster_quant_tar $(CHK)/data/cluster_quant.tar.gz --tracking $(CHK)/data/tracking.tsv.gz \
		--bam $(D)/reads.bam --cell_clusters $(D)/cell_clusters.tsv --max_reads 30 --outdir $(CHK)
	python3 $(UTIL)/extract_isoform_read_tracks.py --transcripts $(CHK_TX) --region $(CHK_RG) --tracking $(D)/tracking.tsv.gz \
		--bam $(D)/reads.bam --cell_clusters $(D)/cell_clusters.tsv --output read_tracks/extract.reads.tsv
	python3 $(UTIL)/extract_isoform_read_tracks.py --transcripts chunk_03@$(CHK_TX) --region $(CHK_RG) --tracking $(CHK)/data/tracking.tsv.gz \
		--bam $(D)/reads.bam --cell_clusters $(D)/cell_clusters.tsv --output $(CHK)/extract.reads.tsv
	Rscript count_reads.R $(D)/tracking.tsv.gz read_tracks/counts.totals.tsv
	Rscript count_reads.R $(CHK)/data/tracking.tsv.gz $(CHK)/counts.totals.tsv
	python3 check_chunk_ids.py --compare read_tracks $(CHK)
CHK_TX := t:chr6:+:comp-487:iso-6
CHK_RG := chr6:31614000-31618000

# no WDL in this test; the target exists for testing/single_cells' loop over test dirs
test_wdls:
	@echo "sc_site_usage: no WDL to test"

figures: read_tracks/manifest.tsv
	Rscript figures.R

clean:
	rm -rf support read_tracks read_tracks.*.pdf $(P).* dexseq.*.log make.log $(STR) sp_build sp_matrix
