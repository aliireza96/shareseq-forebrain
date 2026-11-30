# Annotate SHARE-seq windows with external E14.5 ATAC and CTCF ChIP peaks.
suppressPackageStartupMessages({library(data.table); library(GenomicRanges)})
script <- normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE)))
root <- dirname(dirname(script))
out <- file.path(root, "tables/motif_regions")
atac <- file.path(dirname(dirname(root)), "public_3Dgenome_4DN/encode_gorkin_E14.5_forebrain_atac",
                  "ENCODE_E14.5_forebrain_ATAC_conservativeIDR_peaks_ENCFF776MOH.bed.gz")
chip <- file.path(root, "reference/ENCFF756OJJ.bed.gz")
stopifnot(unname(tools::md5sum(atac)) == "4072ac1fb29c1911cabe5cff44ea1e0d",
          unname(tools::md5sum(chip)) == "bce26f78345e9fe4fc8dee7ccc868fde")
bed <- function(path) {
  x <- fread(path, header=FALSE, select=1:3)
  GRanges(x$V1, IRanges(x$V2+1L, x$V3))
}
x <- fread(file.path(out, "motif_region_results.tsv.gz"))[scope=="Measurable",
    .(site, feature, direction, promoter_genes, WT_forebrain_CTCF=primary_WT_peak|alternative_WT_peak)]
windows <- GRanges(x$feature)
x[, WT_forebrain_ATAC := overlapsAny(windows, bed(atac))]
x[, WT_whole_brain_CTCF := overlapsAny(windows, bed(chip))]
refs <- c("WT_forebrain_CTCF", "WT_whole_brain_CTCF", "WT_forebrain_ATAC")
long <- melt(x, id.vars=c("site","direction"), measure.vars=refs, variable.name="reference",
             value.name="overlap")
summary <- long[, .(total=.N, overlap=sum(overlap), percent=100*mean(overlap)), by=.(direction,reference)]
fwrite(x, file.path(out, "public_reference_by_region.tsv.gz"), sep="\t", na="NA")
fwrite(summary, file.path(out, "public_reference_summary.tsv"), sep="\t")
print(summary)
