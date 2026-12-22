#!/usr/bin/env Rscript
  
suppressPackageStartupMessages(library("argparse"))
parser = ArgumentParser()
parser$add_argument("--sparseM_dir", help="sparse matrix directory (10x style)", required=TRUE, nargs=1)
parser$add_argument("--clusters", help="file containing cell_barcode(tab)cluster_id (ignores header row)", required=TRUE, nargs=1)
parser$add_argument("--output_matrix", help="name of output matrix file", required=TRUE, nargs=1)
parser$add_argument("--min_counts", help="minimum read counts to consider as expressed (default: 0.5)", default=0.5, type="double")
args = parser$parse_args()    

sparseM_dir = args$sparseM_dir
clusters_file = args$clusters
output_matrix_filename = args$output_matrix
min_counts = args$min_counts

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

message("-creating expression fraction matrix")
seurat_obj = seurat_obj <- CreateSeuratObject(counts = data)

# Read in the cluster assignments (cell_barcode and cluster_id)
cluster_df <- read.delim(clusters_file, header = FALSE, skip=1, stringsAsFactors = FALSE)
colnames(cluster_df) = c("cell_barcode", "cluster_id")

# Ensure the cell barcodes match those in the Seurat object
# Filter to matching barcodes just in case
common_barcodes <- intersect(cluster_df$cell_barcode, colnames(seurat_obj))
cluster_df <- cluster_df[cluster_df$cell_barcode %in% common_barcodes, ]

# Drop cells in no cluster (a matrix from a pooled quant holds every barcode); otherwise the
# reorder below brings them back with an NA cluster.
seurat_obj <- subset(seurat_obj, cells = common_barcodes)

# Set cell barcodes as rownames (required for setting identities)
rownames(cluster_df) <- cluster_df$cell_barcode

# Reorder to match Seurat object's column order
cluster_df <- cluster_df[colnames(seurat_obj), , drop = FALSE]

# Add cluster assignments as metadata
seurat_obj$assigned_cluster <- as.factor(cluster_df$cluster_id)

# Set the identities (Idents) of the Seurat object to these cluster labels
Idents(seurat_obj) <- seurat_obj$assigned_cluster

###############################
## get expression fractions per cluster
# Extract the raw counts matrix.
# SeuratObject >= 5 requires `layer`, while older versions still use `slot`.
counts <- tryCatch(
  GetAssayData(seurat_obj, layer = "counts"),
  error = function(e) {
    GetAssayData(seurat_obj, slot = "counts")
  }
)

# Get cluster assignments
clusters <- Idents(seurat_obj)

# Create binary expression matrix (1 if >= min_counts, 0 otherwise)
expressed_matrix <- counts >= min_counts

# Calculate fraction of cells expressing each gene per cluster
fraction_matrix <- t(sapply(levels(clusters), function(clust) {
  # Get the column indices for cells in this cluster
  cells_in_cluster <- WhichCells(seurat_obj, idents = clust)
  
  # Subset the binary expression matrix for this cluster
  cluster_expression <- expressed_matrix[, cells_in_cluster, drop = FALSE]
  
  # Calculate fraction of cells expressing each gene
  Matrix::rowMeans(cluster_expression)
}))

# Transpose so that rows are genes and columns are clusters
fraction_matrix <- t(fraction_matrix)

# Optional: add gene names as rownames
rownames(fraction_matrix) <- restore_input_ids(rownames(counts))
colnames(fraction_matrix) <- paste0("Cluster_", levels(clusters))

message("writing ", output_matrix_filename)
write.table(fraction_matrix, output_matrix_filename, sep="\t", quote=F)

quit(save = "no", status = 0, runLast = FALSE)
