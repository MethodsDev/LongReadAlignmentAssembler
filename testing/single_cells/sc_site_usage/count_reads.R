#!/usr/bin/env Rscript
# unique full-splice-match reads per isoform and cluster, by the notebooks' helper: count_reads.R TRACKING OUTPUT
suppressMessages({library(tidyverse); library(cowplot)})
args = commandArgs(trailingOnly = TRUE)
lraa_home = Sys.getenv("LRAA_HOME", normalizePath("../../.."))
source(file.path(lraa_home, "util/sc/notebook_templates/site_usage_funcs.R"))
count_isoform_reads_by_cluster(args[1], "data/cell_clusters.tsv") %>% arrange(cluster, transcript_id) %>% write_tsv(args[2])
