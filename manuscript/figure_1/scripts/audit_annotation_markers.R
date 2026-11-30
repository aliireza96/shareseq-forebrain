# Positive annotation markers in the locked atlas table and the plotted A/B cohort.
suppressPackageStartupMessages({library(SeuratObject); library(Matrix); library(edgeR)})
src <- sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE))
f1 <- dirname(dirname(normalizePath(src)))
results <- file.path(dirname(dirname(f1)), "study/downstream/results")
cells <- read.delim(file.path(f1,"data/1C_atlas.tsv"))
stopifnot(nrow(cells)==8593L, !anyDuplicated(cells$barcode), setequal(cells$litter,c("A_Run2","B_prevRep1")))
obj <- readRDS(file.path(results,"objects/03_final_annotated.rds"))
stopifnot(identical(cells$umap_label,as.character(obj[[]][cells$barcode,"umap_label"])))
counts <- LayerData(obj,assay="RNA",layer="counts")[,cells$barcode,drop=FALSE]
rm(obj); invisible(gc())
emb <- interaction(cells$litter,cells$sex,cells$zygosity,drop=TRUE)
embryos <- levels(emb)
sum_by <- function(keep) sapply(embryos,function(e) Matrix::rowSums(counts[,keep & emb==e,drop=FALSE]))
total <- sum_by(rep(TRUE,nrow(cells)))
markers <- list()
for (type in unique(cells$umap_label)) {
    target <- sum_by(cells$umap_label==type)
    pool <- cbind(total-target,target)
    colnames(pool) <- paste(rep(c("rest","target"),each=length(embryos)),rep(embryos,2),sep="_")
    design <- model.matrix(~factor(rep(embryos,2))+factor(rep(c("rest","target"),each=length(embryos))))
    d <- DGEList(pool)
    d <- d[filterByExpr(d,group=rep(1:2,each=length(embryos))),,keep.lib.sizes=FALSE]
    d <- calcNormFactors(d)
    d <- estimateDisp(d,design,robust=TRUE)
    fit <- glmQLFit(d,design,robust=TRUE)
    tab <- topTags(glmQLFTest(fit,coef=ncol(design)),n=Inf)$table
    cp <- cpm(d)
    direction <- rowSums(cp[,9:16]>cp[,1:8])
    markers[[type]] <- data.frame(celltype=type,gene=rownames(tab),AB_log2FC=tab$logFC,AB_FDR=tab$FDR,
                                  embryos_higher=unname(direction[rownames(tab)]))
}
ab <- do.call(rbind,markers)
atlas <- read.delim(file.path(results,"tables/02c_markers_all_significant.tsv"))
labels <- read.delim(file.path(results,"tables/03_curated_annotation.tsv"))
atlas$celltype <- labels$umap_label[match(atlas$cluster,labels$cluster)]
x <- merge(subset(ab,AB_FDR<.05 & AB_log2FC>0),
           subset(atlas,p_val_adj<.05 & avg_log2FC>0,select=c(celltype,gene,cluster,avg_log2FC,p_val_adj)),by=c("celltype","gene"))
write.table(x,file.path(f1,"data/AB_confirmed_atlas_markers.tsv"),quote=FALSE,sep="\t",row.names=FALSE)
# Within-nucleus evidence of cycling among ventral-lineage cells in cluster 6.
ms <- c("Mki67","Top2a","Dlx2","Dlx5","Gad1","Gad2","Meis2","Dcx","Syt1","Myt1l")
v <- cells$umap_label=="Ventral IPC"
m <- as.matrix(counts[ms,v]>0)
cyc <- m["Mki67",] | m["Top2a",]
vent <- colSums(m[c("Dlx2","Dlx5","Gad1","Gad2"),,drop=FALSE])>0
tab <- do.call(rbind,lapply(embryos,function(e){
 k <- emb[v]==e
 data.frame(embryo=e,n=sum(k),cycling=sum(k & cyc),ventral=sum(k & vent),both=sum(k & cyc & vent),
            Gad2=sum(k & m["Gad2",]),Dlx5=sum(k & m["Dlx5",]),Dcx=sum(k & m["Dcx",]))
}))
write.table(tab,file.path(f1,"data/ventral_IPC_codetection.tsv"),quote=FALSE,sep="\t",row.names=FALSE)
