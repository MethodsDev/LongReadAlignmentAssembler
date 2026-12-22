#!/usr/bin/env Rscript


suppressPackageStartupMessages(library("argparse"))

parser = ArgumentParser()
parser$add_argument("--sparseM_dir", help="sparse matrix directory (10x style)", required=TRUE, nargs=1)
parser$add_argument("--output_matrix", help="name of output matrix file", required=TRUE, nargs=1)

args = parser$parse_args()    
sparseM_dir = args$sparseM_dir
output_matrix_filename = args$output_matrix

library(Seurat)
library(tidyverse)
library(Matrix)


message("Reading ", sparseM_dir)
data = Read10X(data.dir=sparseM_dir,
               gene.column = 1,
               cell.column = 2,
               unique.features = TRUE,
               strip.suffix = FALSE)

# Seurat (CreateSeuratObject) replaces '_' with '-' in feature names, and LRAA ids carry '_' (the
# chunk prefix of pooled-run ids, chr10_00_minus@t:...), so outputs map Seurat's names back to the
# input ids; otherwise they no longer match the GTF or the splice-hash table.
seurat_name_to_input_id <- setNames(rownames(data), gsub("_", "-", rownames(data)))
if (anyDuplicated(names(seurat_name_to_input_id))) {
  stop("feature ids that differ only by '_' versus '-' cannot be told apart after Seurat renames them")
}
restore_input_ids <- function(seurat_names) {
  ids <- unname(seurat_name_to_input_id[seurat_names])
  if (anyNA(ids)) {
    stop("could not map Seurat feature names back to input ids: ", paste(head(seurat_names[is.na(ids)]), collapse = ", "))
  }
  ids
}


message("-creating pseudobulk matrix")

seurat_obj = seurat_obj <- CreateSeuratObject(counts = data)

pseudobulk = AggregateExpression(seurat_obj)
for (assay_name in names(pseudobulk)) {
  rownames(pseudobulk[[assay_name]]) <- restore_input_ids(rownames(pseudobulk[[assay_name]]))
}

message("-writing ", output_matrix_filename)
write.table(pseudobulk, file=output_matrix_filename, sep="\t", quote=F, col.names=F)

quit(save = "no", status = 0, runLast = FALSE)
