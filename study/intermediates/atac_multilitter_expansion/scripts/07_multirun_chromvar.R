#!/usr/bin/env Rscript
# Multi-run rescue: recompute chromVAR on run2 + prev1 + prev2 together (one peak set, one background),
# using prev-run ATAC fragments (prev1 has a REAL Male Control, 508 cells). Enables within-LITTER
# het-vs-control meta across 3 litters (run2=A, prev1=B, prev2=C), matching the RNA 07f method.
suppressMessages({library(Seurat); library(Signac); library(data.table); library(Matrix); library(GenomeInfoDb)
  library(BSgenome.Mmusculus.UCSC.mm10); library(JASPAR2020); library(TFBSTools); library(motifmatchr)
  library(chromVAR); library(SummarizedExperiment); library(BiocParallel)})
set.seed(1); register(SerialParam()); t0<-Sys.time(); say<-function(...) cat(sprintf("[%s] ",format(Sys.time(),"%H:%M:%S")),...,"\n")
DIR<-"study/intermediates/atac_multilitter_expansion"
CV <-"study/downstream/results/objects/10_run2_chromvar.rds"
REF<-"study/downstream/results/telencephalic_only/supporting_analyses/telencephalic_recluster/downstream/objects/27_telencephalic_recluster_downstream_annotated.rds"
MERGED<-"clean_fastq_files/ATAC_fragments/merged/ATAC_merged.fragments.bed.gz"
ckpt<-file.path(DIR,"objects","multirun_peakmat.rds")
if (file.exists(ckpt)) {
  say("loading peak-matrix checkpoint"); L<-readRDS(ckpt); comb<-L$comb; meta<-L$meta; peaks_gr<-L$peaks_gr
} else {
  say("loading run2 chromVAR object"); cv<-readRDS(CV)
  run2_mat<-GetAssayData(cv, assay="ATAC", layer="counts")
  peaks<-rownames(run2_mat); sep<-if(grepl(":",peaks[1])) c(":","-") else c("-","-")
  say("consensus peaks:", length(peaks), "| sep:", paste(sep,collapse=""))
  peaks_gr<-StringToGRanges(peaks, sep=sep)
  r2<-cv@meta.data[colnames(run2_mat),c("umap_label","sex","zygosity")]; r2$run<-"run2"
  say("loading atlas for prev-cell labels"); at<-readRDS(REF); amd<-at@meta.data
  prev<-data.table(name=rownames(amd), umap_label=as.character(amd$umap_label), sex=amd$sex, zygosity=amd$zygosity, run=amd$run)[run %in% c("prev1","prev2") & !is.na(umap_label)]
  prev[, core := gsub("\\+",",",sub("^prev[12]_","",name))]
  prev[, full := paste0(core, ",", ifelse(run=="prev1","P1.01","P1.03"))]
  say("prev cells with a label:", nrow(prev), "; counting prev fragments in peaks...")
  frags<-CreateFragmentObject(MERGED, cells=prev$full)
  pm<-FeatureMatrix(fragments=frags, features=peaks_gr, cells=prev$full)
  pm<-pm[,prev$full[prev$full %in% colnames(pm)],drop=FALSE]; keep<-prev[match(colnames(pm), full)]
  rownames(pm)<-peaks; colnames(pm)<-keep$name
  comb<-cbind(run2_mat, pm)
  meta<-rbind(r2, data.frame(umap_label=keep$umap_label, sex=keep$sex, zygosity=keep$zygosity, run=keep$run, row.names=keep$name))
  saveRDS(list(comb=comb, meta=meta, peaks_gr=peaks_gr), ckpt); say("checkpoint saved")
}
say("combined:", paste(dim(comb),collapse=" x ")); print(table(meta$run, meta$sex, meta$zygosity))
# --- chromVAR directly (chromVAR pkg) ---
se<-SummarizedExperiment(assays=list(counts=comb), rowRanges=peaks_gr)
se<-addGCBias(se, genome=BSgenome.Mmusculus.UCSC.mm10)
ok<-!is.na(rowData(se)$bias) & Matrix::rowSums(comb)>0; se<-se[ok,]; say("peaks after GC/nonzero filter:", nrow(se))
pfm<-getMatrixSet(JASPAR2020, list(collection="CORE", tax_group="vertebrates"))
say("matching motifs"); mix<-matchMotifs(pfm, se, genome=BSgenome.Mmusculus.UCSC.mm10)
say("computing deviations"); dv<-computeDeviations(object=se, annotations=mix)
dev<-deviationScores(dv)      # motifs x cells (z); rownames = JASPAR MA ids
say("chromVAR deviations:", paste(dim(dev),collapse=" x "))
saveRDS(list(dev=dev, meta=meta), file.path(DIR,"objects","multirun_chromvar.rds"))
say("DONE_MULTIRUN mins:", round(as.numeric(difftime(Sys.time(),t0,units="mins")),1))
