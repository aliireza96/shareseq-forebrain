# A+B display embedding from retained nuclei and existing cell identities.
suppressPackageStartupMessages({library(Seurat); library(harmony); library(Matrix)})
args <- commandArgs(trailingOnly=TRUE)
atlas <- readRDS(args[1])
md <- atlas[[]]
md <- md[md$litter %in% c("A_Run2","B_prevRep1") & md$include_primary & md$include_telencephalon,]
stopifnot(nrow(md)==8593, length(unique(md$umap_label))==9)
raw <- LayerData(atlas, assay="RNA", layer="counts")[,rownames(md)]
o <- CreateSeuratObject(raw, meta.data=md[,c("litter","umap_label","sex","zygosity")])
rm(atlas,raw); invisible(gc())
set.seed(42)
o <- NormalizeData(o,verbose=FALSE)
markers <- c("Pax6","Hes5","Nfia","Egfr","Eomes","Neurod2","Satb2","Tbr1","Trp73","Reln","Dlx2","Meis2","Isl1","Ebf1","Lhx6","Erbb4","Lhx8","Adarb2")
cnt <- LayerData(o,assay="RNA",layer="counts")[markers,,drop=FALSE]
expr <- LayerData(o,assay="RNA",layer="data")[markers,,drop=FALSE]
tab <- do.call(rbind,lapply(unique(as.character(o$umap_label)),function(ct){
  k<-as.character(o$umap_label)==ct
  data.frame(celltype=ct,gene=markers,n=sum(k),pct_detected=100*rowMeans(cnt[,k]>0),
             log_mean_norm=log1p(rowMeans(expm1(expr[,k]))))
}))
write.table(tab,file.path(args[2],"S1B_markers.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
o <- FindVariableFeatures(o,nfeatures=2000,verbose=FALSE)
o <- ScaleData(o,features=VariableFeatures(o),verbose=FALSE)
o <- RunPCA(o,npcs=30,verbose=FALSE,seed.use=42)
o <- RunHarmony(o,group.by.vars="litter", reduction.use="pca", dims.use=1:30, verbose=FALSE)
o <- RunUMAP(o,reduction="harmony",dims=1:30,seed.use=42,verbose=FALSE)
u <- Embeddings(o,"umap")
out <- data.frame(barcode=rownames(u),umap1=u[,1],umap2=u[,2],o[[]][rownames(u),c("umap_label","litter","sex","zygosity")])
write.table(out,file.path(args[2],"1C_atlas.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
