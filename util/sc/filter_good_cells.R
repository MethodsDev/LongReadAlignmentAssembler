#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(argparse)
  library(Matrix)
  library(DropletUtils)
})

# Argument parser for command-line execution.
parser <- ArgumentParser(description='Filter sparse matrix to retain only good cells using emptyDrops')
parser$add_argument("--matrix_dir", required=TRUE, 
                    help="Input directory containing matrix.mtx.gz, features.tsv.gz, and barcodes.tsv.gz")
parser$add_argument("--output_dir", required=TRUE, 
                    help="Output directory for filtered matrix")
parser$add_argument("--fdr_threshold", type="double", default=0.01, 
                    help="FDR threshold for emptyDrops (default: 0.01)")
parser$add_argument("--lower", type="integer", default=NULL, 
                    help="Lower UMI count threshold for emptyDrops (default: auto)")
parser$add_argument("--seed", type="integer", default=1,
                    help=paste("Random seed for the emptyDrops Monte Carlo p-value",
                               "simulation (default: 1). Leaving this unset is what made",
                               "two runs of one library disagree on ~8 cells in 15k."))
parser$add_argument("--alpha", default="Inf",
                    help=paste("emptyDrops alpha, the Dirichlet-multinomial overdispersion of",
                               "the ambient profile (default: Inf, a plain multinomial, the",
                               "DropletUtils default since 1.28). 'estimate' or 'NULL' fits it",
                               "from the ambient barcodes (alpha=NULL). Always passed",
                               "explicitly, so a DropletUtils default change cannot move it."))
parser$add_argument("--retain", type="double", default=NULL,
                    help=paste("emptyDrops retain: barcodes with at least this many UMIs are",
                               "cells regardless of the test (default: unset, the",
                               "barcodeRanks knee DropletUtils computes)"))
parser$add_argument("--emptydrops_table", default=NULL,
                    help=paste("Optional: write the full emptyDrops table (barcode, Total,",
                               "LogProb, PValue, FDR, Limited) here as a gzipped TSV"))
parser$add_argument("--isoform_matrix_dir", default=NULL, 
                    help="Optional: Input directory for isoform sparse matrix to filter with same cells")
parser$add_argument("--isoform_output_dir", default=NULL, 
                    help="Optional: Output directory for filtered isoform matrix")
parser$add_argument("--splice_pattern_matrix_dir", default=NULL, 
                    help="Optional: Input directory for splice pattern sparse matrix to filter with same cells")
parser$add_argument("--splice_pattern_output_dir", default=NULL, 
                    help="Optional: Output directory for filtered splice pattern matrix")
parser$add_argument("--gene_matrix_dir", default=NULL,
                    help=paste("Optional: the standard gene matrix, filtered to the same cells,",
                               "when --matrix_dir holds a different basis (single-nucleus mode",
                               "calls cells on gene_full, which counts intronic reads)"))
parser$add_argument("--gene_output_dir", default=NULL,
                    help="Optional: Output directory for the filtered --gene_matrix_dir")
args <- parser$parse_args()

# Extract arguments
matrix_dir <- args$matrix_dir
output_dir <- args$output_dir
fdr_threshold <- args$fdr_threshold
lower_threshold <- args$lower
seed <- args$seed
alpha_arg <- trimws(as.character(args$alpha))
alpha_value <- if (tolower(alpha_arg) %in% c("estimate", "null", "")) {
  NULL
} else {
  a <- suppressWarnings(as.numeric(alpha_arg))
  if (is.na(a) || a <= 0) stop("--alpha must be a positive number, Inf, or 'estimate': ", alpha_arg)
  a
}
retain_value <- args$retain
emptydrops_table <- args$emptydrops_table
isoform_matrix_dir <- args$isoform_matrix_dir
isoform_output_dir <- args$isoform_output_dir
splice_pattern_matrix_dir <- args$splice_pattern_matrix_dir
splice_pattern_output_dir <- args$splice_pattern_output_dir
gene_matrix_dir <- args$gene_matrix_dir
gene_output_dir <- args$gene_output_dir

# Validate input directory
if (!dir.exists(matrix_dir)) {
  stop("Input directory does not exist: ", matrix_dir)
}

# Create output directory
if (!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE)
  message("Created output directory: ", output_dir)
}

# Read sparse matrix files
message("Reading sparse matrix from: ", matrix_dir)
matrix_file <- file.path(matrix_dir, "matrix.mtx.gz")
features_file <- file.path(matrix_dir, "features.tsv.gz")
barcodes_file <- file.path(matrix_dir, "barcodes.tsv.gz")

# Check if files exist
if (!file.exists(matrix_file)) {
  # Try without .gz extension
  matrix_file <- file.path(matrix_dir, "matrix.mtx")
  if (!file.exists(matrix_file)) {
    stop("matrix.mtx or matrix.mtx.gz not found in: ", matrix_dir)
  }
}
if (!file.exists(features_file)) {
  features_file <- file.path(matrix_dir, "features.tsv")
  if (!file.exists(features_file)) {
    stop("features.tsv or features.tsv.gz not found in: ", matrix_dir)
  }
}
if (!file.exists(barcodes_file)) {
  barcodes_file <- file.path(matrix_dir, "barcodes.tsv")
  if (!file.exists(barcodes_file)) {
    stop("barcodes.tsv or barcodes.tsv.gz not found in: ", matrix_dir)
  }
}

# Read the sparse matrix
sparse_matrix <- readMM(matrix_file)
features <- readLines(features_file)
barcodes <- readLines(barcodes_file)

# Set dimension names
rownames(sparse_matrix) <- features
colnames(sparse_matrix) <- barcodes

message("Loaded matrix: ", nrow(sparse_matrix), " features x ", ncol(sparse_matrix), " barcodes")
message("Total UMI count: ", sum(sparse_matrix))

# Run emptyDrops with error handling.
#
# emptyDrops estimates its p-values by Monte Carlo simulation from the ambient
# profile, so an unseeded call draws a different simulation on every invocation
# and every barcode whose p-value straddles the FDR threshold flips between
# runs.  Measured on 10x library XP132120: two runs of byte-identical input
# (1,549,813 barcodes, matching UMI totals to seven decimals) selected 15,266
# and 15,274 cells, and Seurat amplified those 8 to 55 differing cells.  This
# one call was the whole pipeline's only source of run-to-run drift.
#
# ONE set.seed here governs every path below.  The two calls in the tryCatch
# body are the arms of an if/else -- exactly one of them runs -- and the third
# is reached only after one of those raised, from an RNG state that is itself a
# deterministic function of this seed and the input matrix.  So a fixed seed
# fixes the whole sequence, not merely its first draw.
set.seed(seed)

# alpha and retain are passed explicitly (alpha=NULL and retain=NULL by name), so
# what was asked for is what ran, whatever the installed DropletUtils defaults are.
run_empty_drops <- function(lower = NULL) {
  ed_args <- list(sparse_matrix, alpha = alpha_value, retain = retain_value)
  if (!is.null(lower)) ed_args$lower <- lower
  do.call(emptyDrops, ed_args)
}

message("Running emptyDrops (DropletUtils ", as.character(packageVersion("DropletUtils")),
        ") with FDR threshold: ", fdr_threshold, ", seed: ", seed,
        ", alpha: ", if (is.null(alpha_value)) "estimate" else alpha_value,
        ", retain: ", if (is.null(retain_value)) "knee" else retain_value)
droplet_measure <- tryCatch({
  if (!is.null(lower_threshold)) {
    message("Using lower threshold: ", lower_threshold)
    run_empty_drops(lower_threshold)
  } else {
    run_empty_drops()
  }
}, error = function(e) {
  if (grepl("no counts available", e$message)) {
    message("Default emptyDrops failed; retrying with lower = 0.")
    run_empty_drops(0)
  } else {
    stop(e)
  }
})
ed_meta <- S4Vectors::metadata(droplet_measure)
fitted_alpha <- if (is.null(ed_meta$alpha)) NA else ed_meta$alpha

if (!is.null(emptydrops_table)) {
  ed_tab <- data.frame(barcode = rownames(droplet_measure),
                       Total = droplet_measure$Total,
                       LogProb = droplet_measure$LogProb,
                       PValue = droplet_measure$PValue,
                       FDR = droplet_measure$FDR,
                       Limited = droplet_measure$Limited)
  con <- gzfile(emptydrops_table, "wt")
  write.table(ed_tab, con, sep = "\t", row.names = FALSE, quote = FALSE, na = "NA")
  close(con)
  message("emptyDrops table written to: ", emptydrops_table)
}

# Identify good cells based on FDR threshold
good_cells_idx <- which(droplet_measure$FDR <= fdr_threshold)
n_good_cells <- length(good_cells_idx)

if (n_good_cells == 0) {
  stop("No cells passed the FDR threshold of ", fdr_threshold, 
       ". Consider adjusting --fdr_threshold or --lower parameters.")
}

message("Found ", n_good_cells, " good cells (", 
        round(100 * n_good_cells / ncol(sparse_matrix), 2), "% of total)")

# Filter the sparse matrix
filtered_matrix <- sparse_matrix[, good_cells_idx]
filtered_barcodes <- barcodes[good_cells_idx]

message("Filtered matrix: ", nrow(filtered_matrix), " features x ", 
        ncol(filtered_matrix), " barcodes")
message("Filtered UMI count: ", sum(filtered_matrix))

# Write filtered matrix
message("Writing filtered matrix to: ", output_dir)
writeMM(obj = filtered_matrix, file = file.path(output_dir, "matrix.mtx"))
write(features, file = file.path(output_dir, "features.tsv"))
write(filtered_barcodes, file = file.path(output_dir, "barcodes.tsv"))

# Compress output files
message("Compressing output files...")
system(paste0("gzip -f ", file.path(output_dir, "matrix.mtx")))
system(paste0("gzip -f ", file.path(output_dir, "features.tsv")))
system(paste0("gzip -f ", file.path(output_dir, "barcodes.tsv")))

# Write summary statistics.  The seed is recorded because it is what makes this
# cell set reproducible; a summary that reports the cell count without the seed
# that produced it cannot be checked against a re-run.
# The emptyDrops call is recorded too: the DropletUtils version, alpha as asked for and
# as used (fitted when estimated), retain as used (the knee when unset) and lower, so a
# cell set can be reproduced and a version's default change seen.
summary_stats <- data.frame(
  Metric = c("Input Barcodes", "Input UMI Count", 
             "Filtered Barcodes", "Filtered UMI Count",
             "Fraction Barcodes Retained", "Fraction UMI Retained",
             "FDR Threshold", "Random Seed",
             "DropletUtils Version", "Alpha Requested", "Alpha Used",
             "Retain Requested", "Retain Used", "Lower Used",
             "Barcodes Tested", "Barcodes Limited"),
  Value = c(ncol(sparse_matrix), sum(sparse_matrix),
            ncol(filtered_matrix), sum(filtered_matrix),
            round(ncol(filtered_matrix) / ncol(sparse_matrix), 4),
            round(sum(filtered_matrix) / sum(sparse_matrix), 4),
            fdr_threshold, seed,
            as.character(packageVersion("DropletUtils")),
            if (is.null(alpha_value)) "estimate" else as.character(alpha_value),
            as.character(fitted_alpha),
            if (is.null(retain_value)) "knee" else as.character(retain_value),
            as.character(ed_meta$retain), as.character(ed_meta$lower),
            sum(!is.na(droplet_measure$FDR)),
            sum(droplet_measure$Limited %in% TRUE))
)

summary_file <- file.path(output_dir, "filtering_summary.tsv")
write.table(summary_stats, file = summary_file, sep = "\t", 
            row.names = FALSE, quote = FALSE)
message("Summary statistics written to: ", summary_file)

# Print summary to console
message("\nFiltering Summary:")
print(summary_stats)

message("\nFiltering complete!")

# Helper function to filter additional sparse matrices using the same good cell barcodes
filter_additional_matrix <- function(input_dir, output_dir, good_barcodes) {
  message("\n--- Filtering additional sparse matrix ---")
  message("Input directory: ", input_dir)
  message("Output directory: ", output_dir)
  
  # Read matrix files
  matrix_file <- file.path(input_dir, "matrix.mtx.gz")
  features_file <- file.path(input_dir, "features.tsv.gz")
  barcodes_file <- file.path(input_dir, "barcodes.tsv.gz")
  
  # Check if files exist (try without .gz extension if not found)
  if (!file.exists(matrix_file)) {
    matrix_file <- file.path(input_dir, "matrix.mtx")
    if (!file.exists(matrix_file)) {
      stop("matrix.mtx or matrix.mtx.gz not found in: ", input_dir)
    }
  }
  if (!file.exists(features_file)) {
    features_file <- file.path(input_dir, "features.tsv")
    if (!file.exists(features_file)) {
      stop("features.tsv or features.tsv.gz not found in: ", input_dir)
    }
  }
  if (!file.exists(barcodes_file)) {
    barcodes_file <- file.path(input_dir, "barcodes.tsv")
    if (!file.exists(barcodes_file)) {
      stop("barcodes.tsv or barcodes.tsv.gz not found in: ", input_dir)
    }
  }
  
  # Read the sparse matrix
  sparse_matrix <- readMM(matrix_file)
  features <- readLines(features_file)
  barcodes <- readLines(barcodes_file)
  
  # Set dimension names
  rownames(sparse_matrix) <- features
  colnames(sparse_matrix) <- barcodes
  
  message("Loaded matrix: ", nrow(sparse_matrix), " features x ", ncol(sparse_matrix), " barcodes")
  
  # Find indices of good cells in this matrix
  good_cells_idx <- which(barcodes %in% good_barcodes)
  
  if (length(good_cells_idx) == 0) {
    warning("No matching good cell barcodes found in this matrix!")
    return(NULL)
  }
  
  message("Found ", length(good_cells_idx), " matching good cells in this matrix")
  
  # Filter the sparse matrix to keep only good cells
  filtered_matrix <- sparse_matrix[, good_cells_idx]
  filtered_barcodes <- barcodes[good_cells_idx]
  
  message("Filtered matrix: ", nrow(filtered_matrix), " features x ", ncol(filtered_matrix), " barcodes")
  
  # Create output directory
  if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE)
    message("Created output directory: ", output_dir)
  }
  
  # Write filtered matrix
  message("Writing filtered matrix to: ", output_dir)
  writeMM(obj = filtered_matrix, file = file.path(output_dir, "matrix.mtx"))
  write(features, file = file.path(output_dir, "features.tsv"))
  write(filtered_barcodes, file = file.path(output_dir, "barcodes.tsv"))
  
  # Compress output files
  message("Compressing output files...")
  system(paste0("gzip -f ", file.path(output_dir, "matrix.mtx")))
  system(paste0("gzip -f ", file.path(output_dir, "features.tsv")))
  system(paste0("gzip -f ", file.path(output_dir, "barcodes.tsv")))
  
  message("Additional matrix filtering complete!")
}

# Filter isoform matrix if provided
if (!is.null(isoform_matrix_dir) && !is.null(isoform_output_dir)) {
  message("\n========================================")
  message("Filtering isoform sparse matrix")
  message("========================================")
  filter_additional_matrix(isoform_matrix_dir, isoform_output_dir, filtered_barcodes)
}

# Filter splice pattern matrix if provided
if (!is.null(splice_pattern_matrix_dir) && !is.null(splice_pattern_output_dir)) {
  message("\n========================================")
  message("Filtering splice pattern sparse matrix")
  message("========================================")
  filter_additional_matrix(splice_pattern_matrix_dir, splice_pattern_output_dir, filtered_barcodes)
}

# Filter the standard gene matrix if it is not the one the cells were called on
if (!is.null(gene_matrix_dir) && !is.null(gene_output_dir)) {
  message("\n========================================")
  message("Filtering gene sparse matrix")
  message("========================================")
  filter_additional_matrix(gene_matrix_dir, gene_output_dir, filtered_barcodes)
}

message("\n========================================")
message("All filtering operations complete!")
message("========================================")
