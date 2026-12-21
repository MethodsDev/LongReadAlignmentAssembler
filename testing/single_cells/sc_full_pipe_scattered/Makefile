
test:

include ../../lraa_test_docker.mk

# MINIWDL_CFG and MINIWDL_RUN come from the include above.

test_wdls: check_test_image_revision test_sc_scattered

# LRAA.wdl single_cell mode scattered over four contigs: per-contig shard matrices merged,
# Seurat clusters, per-cluster pseudobulk split from the pooled quant.
test_sc_scattered:
	$(MINIWDL_RUN) ../../../WDL/LRAA.wdl -i LRAA_wf.sc.scattered.inputs.json -d sc_pipe_outdir-sc-scattered $(LRAA_WDL_DOCKER_CORE_SC) $(LRAA_WDL_EXTRA) --verbose
	python3 ../sc_full_pipe/check_sc_outputs.py sc_pipe_outdir-sc-scattered


clean: reclaim_root_owned
	rm -rf ./sc_pipe_outdir* ./__miniwdl_call_cache ./__miniwdl_download_cache
