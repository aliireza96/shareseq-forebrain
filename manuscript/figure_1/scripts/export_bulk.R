# Extract existing transformed expression values from the stored bulk fit.
suppressPackageStartupMessages(library(SummarizedExperiment))
arg <- commandArgs(trailingOnly = TRUE)
mat <- assay(readRDS(arg[1]))
v <- mat["ENSMUSG00000005698", ]
write.table(data.frame(sample=names(v), vst=as.numeric(v)), arg[2],
            sep="\t", row.names=FALSE, quote=FALSE)
