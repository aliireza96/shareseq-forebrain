#!/usr/bin/env Rscript
# Join the unfiltered RNA matrix to ATAC fragment counts by combinatorial barcode.
# The well map has columns round1 and sample, with one row per occupied well.
suppressPackageStartupMessages(library(Matrix))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4L) {
  stop("Usage: barcode_metrics.R matrix_dir atac_bc_nfrags.tsv round1_samples.tsv output.tsv")
}
read_gz <- function(name) {
  read.delim(gzfile(file.path(args[1], name)), header = FALSE)
}
matrix <- readMM(gzfile(file.path(args[1], "matrix.mtx.gz")))
cells <- as.character(read_gz("barcodes.tsv.gz")[[1]])
stopifnot(ncol(matrix) == length(cells), !anyDuplicated(cells))
normalise <- function(x) chartr(",", "+", x)
rna <- data.frame(barcode = normalise(cells), umi = colSums(matrix),
                  genes = colSums(matrix > 0))
atac <- if (file.size(args[2]) == 0) {
  data.frame(barcode = character(), fragments = integer())
} else {
  read.delim(args[2], header = FALSE, col.names = c("barcode", "fragments"))
}
atac$barcode <- normalise(atac$barcode)
wells <- read.delim(args[3], colClasses = "character")
stopifnot(all(c("round1", "sample") %in% names(wells)),
          !anyDuplicated(wells$round1), !anyDuplicated(rna$barcode), !anyDuplicated(atac$barcode))
metrics <- merge(rna, atac, by = "barcode", all = TRUE)
metrics$round1 <- sub("\\+.*", "", metrics$barcode)
metrics$sample <- wells$sample[match(metrics$round1, wells$round1)]
for (field in c("umi", "genes", "fragments")) {
  metrics[[field]][is.na(metrics[[field]])] <- 0
}
message(sum(is.na(metrics$sample)), " barcodes have an unassigned first-round well")
write.table(metrics, args[4], sep = "\t", row.names = FALSE, quote = FALSE)
