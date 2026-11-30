# Only public reference data are used in these embeddings.
suppressPackageStartupMessages(library(SeuratObject))
suppressPackageStartupMessages(library(slingshot))
src <- sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE))
fig <- dirname(dirname(normalizePath(src)))
refs <- file.path(dirname(dirname(fig)), "reference_atlases/E18p5_clean/results/projection_09_rooted_v2/refs/objects")
files <- c(dorsal="09a_dorsal_rg_ipc_exc_reference_lineage.rds",LGE="09a_ventral_lge_spn_reference_lineage.rds",MGE="09a_ventral_mge_in_reference_lineage.rds")
out <- list()
for (lin in names(files)) {
    ref <- readRDS(file.path(refs, files[[lin]]))
    md <- ref[[]]
    keep <- if (lin == "dorsal") md$stage %in% c("E13.5","E14.5") else rep(TRUE,nrow(md))
    md <- md[keep,,drop=FALSE]
    xy <- Embeddings(ref,"umap")[rownames(md),1:2,drop=FALSE]
    lv <- switch(lin, dorsal=as.character(md$celltype_broad_dorsal), LGE=as.character(md$LGE_cluster_label), MGE=as.character(md$MGE_cluster))
    category <- switch(lin, dorsal=c(RG="Radial glia",IPC="Cycling / IPC",Excitatory="Neuron"),
        LGE=c("LGE radial glia / apical progenitors"="Radial glia","Cycling LGE neurogenic progenitors / transit-amplifying IPC-like cells"="Cycling / IPC","vLGE immature striatal projection neurons, likely D1-biased"="Neuron"),
        MGE=c("0"="Cycling / IPC","1"="Neuron","2"="Transitional"))
    stage <- unname(category[lv])
    stopifnot(!anyNA(stage))
    primary <- md$pseudotime_ref
    alternate <- rep(NA_real_,nrow(md))
    if (lin == "LGE") {
        cl <- as.character(md$seurat_clusters)
        ap <- names(which(tapply(md$LGE_root_role=="sensitivity_root",cl,mean)>.5))
        set.seed(42)
        ss <- slingshot(Embeddings(ref,"pca")[,1:20],clusterLabels=cl,start.clus=ap)
        alternate <- rowMeans(slingPseudotime(ss),na.rm=TRUE)
    }
    out[[lin]] <- data.frame(ref_cell=rownames(md),lineage=lin,x=xy[,1],y=xy[,2],stage=stage,
                             ref_native_pt=primary,ref_apical_pt=alternate)
    rm(ref); invisible(gc())
}
dest <- gzfile(file.path(fig,"data/2A_reference_maps.tsv.gz"),"w")
write.table(do.call(rbind,out),dest,sep="\t",row.names=FALSE,quote=FALSE)
close(dest)
