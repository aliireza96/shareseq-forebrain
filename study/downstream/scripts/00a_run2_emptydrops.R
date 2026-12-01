#!/usr/bin/env Rscript
# Rebuild the barcode-level FDR vector consumed by 01_qc_ambient_doublets.R.
# Inputs are the unfiltered Run 2 gene-by-barcode matrix and the Round 1 plate map.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) {
  stop("Usage: Rscript 00a_run2_emptydrops.R matrix_dir round1_samples.tsv output.rds")
}
suppressPackageStartupMessages({
  library(Seurat)
  library(DropletUtils)
  library(BiocParallel)
})
set.seed(1)
matrix_dir <- args[1]
counts <- ReadMtx(mtx = file.path(matrix_dir, "matrix.mtx.gz"),
                  features = file.path(matrix_dir, "features.tsv.gz"),
                  cells = file.path(matrix_dir, "barcodes.tsv.gz"),
                  feature.column = 1)
barcodes <- colnames(counts)
plate <- read.delim(args[2], colClasses = "character")
sample_order <- c("Male_Control", "Male_Het", "Female_Control", "Female_Het")
stopifnot(all(c("round1", "sample") %in% names(plate)), !anyDuplicated(plate$round1),
          !anyDuplicated(barcodes))
well <- sub("[+].*$", "", barcodes)
sample <- plate$sample[match(well, plate$round1)]
if (anyNA(sample) || !setequal(sample, sample_order)) {
  stop("Every barcode must map to a Run 2 sample and all four samples must be represented.")
}

# Preserve column order within each sample and draw from one RNG stream.
fdr <- setNames(rep(NA_real_, ncol(counts)), barcodes)
for (id in sample_order) {
  cols <- which(sample == id)
  calls <- emptyDrops(counts[, cols, drop = FALSE], lower = 100, niters = 20000,
                      BPPARAM = SerialParam())
  fdr[cols] <- calls$FDR
  message(id, ": ", sum(calls$FDR <= 0.10, na.rm = TRUE), " barcodes at FDR <= 0.10")
}

# Keep untested barcodes as NA so stage 01 can match by name at any FDR cutoff.
out <- args[3]
dir.create(dirname(out), showWarnings = FALSE, recursive = TRUE)
tmp <- tempfile("emptyDrops-", tmpdir = dirname(out))
saveRDS(fdr, tmp)
if (!file.rename(tmp, out)) {
  unlink(tmp)
  stop("Could not write ", out)
}
