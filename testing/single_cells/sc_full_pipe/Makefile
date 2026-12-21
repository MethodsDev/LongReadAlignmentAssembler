
test:

include ../../lraa_test_docker.mk

# MINIWDL_CFG and MINIWDL_RUN come from the include above.

# Single-cell mode is LRAA.wdl with single_cell = true (the LRAA_wf.sc.* inputs).
# The singlecell-test-mode-basic.* inputs run the deprecated LRAA-singlecell.wdl wrapper
# unchanged, so method configs written for it keep working for one more release.
test_wdls: check_test_image_revision \
	test_sc_ref_guided test_sc_denovo test_sc_quant_only test_sc_quant_only_LRAA_gtf \
	test_sc_quant_only_nucseq test_sc_denovo_nucseq test_sc_user_clusters test_sc_no_clustering_unscattered \
	test_wrapper_basic test_wrapper_basic_QOnly test_wrapper_basic_QOnly_LRAA_gtf test_wrapper_basic_QOnly_nucseq \
	test_wrapper_refuses_cluster_guided


# ---- LRAA.wdl, single_cell = true ----

test_sc_ref_guided:
	$(MINIWDL_RUN) ../../../WDL/LRAA.wdl -i LRAA_wf.sc.ref_guided.inputs.json -d sc_pipe_outdir-sc-ref_guided $(LRAA_WDL_DOCKER_CORE_SC) $(LRAA_WDL_EXTRA) --verbose
	python3 check_sc_outputs.py sc_pipe_outdir-sc-ref_guided

test_sc_denovo:
	$(MINIWDL_RUN) ../../../WDL/LRAA.wdl -i LRAA_wf.sc.denovo.inputs.json -d sc_pipe_outdir-sc-denovo $(LRAA_WDL_DOCKER_CORE_SC) $(LRAA_WDL_EXTRA) --verbose
	python3 check_sc_outputs.py sc_pipe_outdir-sc-denovo

test_sc_quant_only:
	$(MINIWDL_RUN) ../../../WDL/LRAA.wdl -i LRAA_wf.sc.quant_only.inputs.json -d sc_pipe_outdir-sc-quant_only $(LRAA_WDL_DOCKER_CORE_SC) $(LRAA_WDL_EXTRA) --verbose
	python3 check_sc_outputs.py sc_pipe_outdir-sc-quant_only

# quant_only against an LRAA-built GTF: its features carry LRAA ids, so only
# gffcompare against the reference can name them (a reference-id GTF, as in the
# target above, is named without it and cannot catch a skipped comparison).
test_sc_quant_only_LRAA_gtf:
	$(MINIWDL_RUN) ../../../WDL/LRAA.wdl -i LRAA_wf.sc.quant_only.LRAA_gtf.inputs.json -d sc_pipe_outdir-sc-quant_only-LRAA_gtf $(LRAA_WDL_DOCKER_CORE_SC) $(LRAA_WDL_EXTRA) --verbose
	python3 check_quant_only_LRAA_gtf_symbols.py sc_pipe_outdir-sc-quant_only-LRAA_gtf

# sc_nucseq (single-nucleus mode): gene-body counts, gene_full matrices and clustering on
# them; emptyDrops calls cells on gene_full in the quant-only target.
test_sc_quant_only_nucseq:
	$(MINIWDL_RUN) ../../../WDL/LRAA.wdl -i LRAA_wf.sc.quant_only.nucseq.inputs.json -d sc_pipe_outdir-sc-quant_only-nucseq $(LRAA_WDL_DOCKER_CORE_SC) $(LRAA_WDL_EXTRA) --verbose
	python3 check_nucseq_outputs.py sc_pipe_outdir-sc-quant_only-nucseq

test_sc_denovo_nucseq:
	$(MINIWDL_RUN) ../../../WDL/LRAA.wdl -i LRAA_wf.sc.denovo.nucseq.inputs.json -d sc_pipe_outdir-sc-denovo-nucseq $(LRAA_WDL_DOCKER_CORE_SC) $(LRAA_WDL_EXTRA) --verbose
	python3 check_nucseq_outputs.py sc_pipe_outdir-sc-denovo-nucseq

# cell_clusters_tsv: the supplied clusters drive the pseudobulk split; no filter, no Seurat
test_sc_user_clusters:
	$(MINIWDL_RUN) ../../../WDL/LRAA.wdl -i LRAA_wf.sc.ref_guided.user_clusters.inputs.json -d sc_pipe_outdir-sc-user_clusters $(LRAA_WDL_DOCKER_CORE_SC) $(LRAA_WDL_EXTRA) --verbose
	python3 check_sc_outputs.py sc_pipe_outdir-sc-user_clusters --clusters data/cell_clusters.txt

# sc_cluster_cells = false and scattering = off: matrices only, built from the tracking
test_sc_no_clustering_unscattered:
	$(MINIWDL_RUN) ../../../WDL/LRAA.wdl -i LRAA_wf.sc.ref_guided.no_clustering.unscattered.inputs.json -d sc_pipe_outdir-sc-no_clustering $(LRAA_WDL_DOCKER_CORE_SC) $(LRAA_WDL_EXTRA) --verbose
	python3 check_sc_outputs.py sc_pipe_outdir-sc-no_clustering --no_clusters


# ---- the deprecated LRAA-singlecell.wdl wrapper ----

test_wrapper_basic:
	$(MINIWDL_RUN) ../../../WDL/LRAA-singlecell.wdl -i singlecell-test-mode-basic.inputs.json -d sc_pipe_outdir-basic $(LRAA_WDL_DOCKER_CORE_SC) $(LRAA_WDL_EXTRA) --verbose

test_wrapper_basic_QOnly:
	$(MINIWDL_RUN) ../../../WDL/LRAA-singlecell.wdl -i singlecell-test-mode-basic.QUANTONLY.inputs.json  -d sc_pipe_outdir-basic-QOnly $(LRAA_WDL_DOCKER_CORE_SC) $(LRAA_WDL_EXTRA) --verbose

test_wrapper_basic_QOnly_LRAA_gtf:
	$(MINIWDL_RUN) ../../../WDL/LRAA-singlecell.wdl -i singlecell-test-mode-basic.QUANTONLY.LRAA_gtf.inputs.json -d sc_pipe_outdir-basic-QOnly-LRAA_gtf $(LRAA_WDL_DOCKER_CORE_SC) $(LRAA_WDL_EXTRA) --verbose
	python3 check_quant_only_LRAA_gtf_symbols.py sc_pipe_outdir-basic-QOnly-LRAA_gtf

test_wrapper_basic_QOnly_nucseq:
	$(MINIWDL_RUN) ../../../WDL/LRAA-singlecell.wdl -i singlecell-test-mode-basic.QUANTONLY.nucseq.inputs.json -d sc_pipe_outdir-basic-QOnly-nucseq $(LRAA_WDL_DOCKER_CORE_SC) $(LRAA_WDL_EXTRA) --verbose
	python3 check_nucseq_outputs.py sc_pipe_outdir-basic-QOnly-nucseq

# Cluster-guided discovery was removed: the wrapper must stop with a message before any
# LRAA task starts. miniwdl puts each run in a new timestamped dir under -d. The run is
# in a subshell so that ! negates the whole run, not MINIWDL_RUN's leading assignment.
test_wrapper_refuses_cluster_guided:
	! ( $(MINIWDL_RUN) ../../../WDL/LRAA-singlecell.wdl -i singlecell-test-mode-basic.inputs.json -d sc_pipe_outdir-refuse-cluster-guided single_cell_pipe_mode=cluster-guided $(LRAA_WDL_DOCKER_CORE_SC) $(LRAA_WDL_EXTRA) ) > sc_pipe_outdir-refuse-cluster-guided.log 2>&1
	python3 check_refused_run.py sc_pipe_outdir-refuse-cluster-guided 'cluster-guided isoform discovery was removed'


clean: reclaim_root_owned
	rm -rf ./sc_pipe_outdir* ./__miniwdl_call_cache ./__miniwdl_download_cache

# NOTE: the whole-genome PBMC measurement target that lived here has been
# removed. Its inputs JSON names absolute paths on one workstation
# (/home/unix/bhaas/projects/LRAA_PAPER_Analyses/...), so a tracked target
# pointing at it is dead in any other clone -- which is the same defect as a
# target referencing an ignored file. The measurement it produced is recorded in
# the chunk resource defaults and their comments; to repeat it, write a local
# inputs JSON against your own library and invoke miniwdl directly.
