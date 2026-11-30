# Re-tabulate the historical marker sets in the exact public reference cells used for transfer.
suppressPackageStartupMessages({library(SeuratObject);library(Matrix)})
root <- dirname(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE)))))
objects <- file.path(dirname(dirname(root)), "reference_atlases/E18p5_clean/results/projection_09_rooted_v2/refs/objects")
maps <- read.delim(gzfile(file.path(root,"data/2A_reference_maps.tsv.gz")))
files <- c(dorsal="09a_dorsal_rg_ipc_exc_reference_lineage.rds",LGE="09a_ventral_lge_spn_reference_lineage.rds",MGE="09a_ventral_mge_in_reference_lineage.rds")
genes <- list(dorsal=c("Sox2","Pax6","Fabp7","Hes1","Hes5","Eomes","Neurod1","Insm1","Top2a","Tbr1","Bcl11b","Fezf2","Satb2","Cux1","Cux2","Rorb"),
              LGE=c("Gad1","Gad2","Dlx1","Dlx2","Fabp7","Hes1","Hes5","Ptprz1","Nes","Ascl1","Insm1","Top2a","Ccnd2","Ebf1","Isl1","Zfp503","Foxp1","Bcl11b"),
              MGE=c("Gad2","Nkx2-1","Mki67","Top2a","Ascl1","Hmgb2","Nfix","Hes5","Ccnd2","Olig2","Gad1","Lhx6","Lhx8"))
out <- list()
for (lin in names(files)) {
    ref <- readRDS(file.path(objects,files[[lin]]))
    m <- subset(maps,lineage==lin)
    counts <- LayerData(ref,assay="RNA",layer="counts")
    stopifnot(all(m$ref_cell %in% colnames(counts)),!anyDuplicated(m$ref_cell))
    total <- Matrix::colSums(counts)[m$ref_cell]
    gs <- intersect(genes[[lin]],rownames(counts))
    if(length(gs)!=length(genes[[lin]])) message(lin," missing: ",paste(setdiff(genes[[lin]],gs),collapse=","))
    raw <- counts[gs,m$ref_cell,drop=FALSE]
    scaled <- raw %*% Diagonal(x=10000/as.numeric(total))
    for (state in unique(m$stage)) {
        k <- m$stage==state
        out[[length(out)+1]] <- data.frame(lineage=lin,state=state,gene=gs,n=sum(k),
             pct=100*Matrix::rowMeans(raw[,k,drop=FALSE]>0),logmean=log1p(Matrix::rowMeans(scaled[,k,drop=FALSE])))
    }
    rm(ref,counts);invisible(gc())
}
write.table(do.call(rbind,out),file.path(root,"data/S2_reference_markers.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
