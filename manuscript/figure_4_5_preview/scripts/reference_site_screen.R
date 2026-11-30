# Broad screen for panel 4B, using all independent replicated ChIP intervals and raw fragments.
suppressPackageStartupMessages({
  library(data.table); library(GenomicRanges); library(GenomicFeatures); library(Matrix)
  library(JASPAR2020); library(TFBSTools); library(motifmatchr); library(BSgenome.Mmusculus.UCSC.mm10)
  library(TxDb.Mmusculus.UCSC.mm10.knownGene); library(org.Mm.eg.db)
})
script <- sub("^--file=", "",grep("^--file=",commandArgs(),value=TRUE))
preview <- dirname(dirname(normalizePath(script)))
out <- file.path(preview,"tables"); project <- dirname(dirname(preview))
public <- file.path(project,"public_3Dgenome_4DN")
raw <- file.path(project,"study/downstream")
put <- function(d,file) {
  path <- file.path(out,paste0("reference_",file,".tsv.gz"))
  temp <- tempfile(tmpdir=out,fileext=".tsv.gz")
  on.exit(unlink(temp))
  fwrite(d,temp,sep="\t",na="NA")
  stopifnot(file.rename(temp,path))
}
bed <- function(path){
  a <- fread(file.path(public,path),header=FALSE,select=1:4)
  GRanges(a$V1,IRanges(a$V2+1L,a$V3),label=a$V4)
}
g <- bed("yu_2024_forebrain/GSE200114_CTCF_ChIP_FB_e145.replicated_peaks.narrowPeak.gz")
if ("--alternate-only" %in% commandArgs(trailingOnly=TRUE)) {
  alternate <- bed("yu_2024_forebrain/GSE200114_e14.5_FB_CTCT_ChIP_replicated_peaks.narrowPeak.gz")
  g <- alternate[!overlapsAny(alternate,g)]
  out <- file.path(out,"alternate_reference")
  dir.create(out,showWarnings=FALSE)
}
if ("--motif-regions" %in% commandArgs(trailingOnly=TRUE)) {
  out <- file.path(out,"motif_regions")
  win <- fread(file.path(out,"candidate_intervals.tsv.gz"))
  g <- GRanges(win$feature); g$label <- win$site
}
female_chromosome <- as.character(seqnames(g)) %in% paste0("chr",c(1:19,"X"))
n_chip <- length(g)
motif <- TFBSTools::getMatrixByID(JASPAR2020,"MA0139.1")
match <- motifmatchr::matchMotifs(motif,g,genome=BSgenome.Mmusculus.UCSC.mm10,bg="even",p.cutoff=5e-5)
has_motif <- as.logical(motifMatches(match)[,1])
stopifnot(!anyDuplicated(g$label))
state <- bed("gorkin_2020_chromhmm_forebrain/encode3RenChromHmmForebrainE14.bed.gz")
ov <- findOverlaps(resize(g,1,fix="center"),state)
stopifnot(identical(queryHits(ov),seq_along(g)))
annotation <- data.table(site=g$label,feature=as.character(g),chromhmm=state$label[subjectHits(ov)])
annotation[,':='(canonical_motif=has_motif,female_chromosome=female_chromosome)]
annotation[,class:=fcase(startsWith(chromhmm,"Pr-"),"Promoter",startsWith(chromhmm,"En-"),"Enhancer",
                          startsWith(chromhmm,"Tr-"),"Transcribed",default="Other")]
catalog <- readRDS(file.path(project,"study/motif_screen/tables/ctcf_motif_peaks.rds"))
annotation[,overlaps_ATAC_catalog:=overlapsAny(g,GRanges(catalog$peak))]
txdb <- TxDb.Mmusculus.UCSC.mm10.knownGene
txs <- transcriptsBy(txdb,by="gene"); tx <- unlist(txs,use.names=FALSE); tss <- resize(tx,1,fix="start")
ent <- rep(names(txs),lengths(txs)); syms <- AnnotationDbi::mapIds(org.Mm.eg.db,unique(ent),"SYMBOL","ENTREZID",multiVals="first")
near <- distanceToNearest(g,tss,ignore.strand=TRUE)
stopifnot(identical(queryHits(near),seq_along(g)))
annotation[,distance_to_TSS_bp:=mcols(near)$distance]
nearby <- findOverlaps(g,suppressWarnings(resize(tss,4001,fix="center")),ignore.strand=TRUE)
prom <- unique(data.table(site=g$label[queryHits(nearby)],gene=unname(syms[ent[subjectHits(nearby)]])))[!is.na(gene)]
annotation[prom[,.(promoter_genes=paste(sort(gene),collapse=", ")),by=site],on="site",promoter_genes:=i.promoter_genes]
boundary <- bed("bonev_2017/4dn/Bonev_NPC_boundaries_4DNFIMMHY96D.bed.gz")
annotation[,near_NPC_boundary:=overlapsAny(g,suppressWarnings(resize(boundary,width(boundary)+10000,fix="center")))]
q <- fread(file.path(raw,"telencephalon_ATAC_analysis/qc/telencephalon_ATAC_per_cell_QC.tsv.gz"))[
  sex=="Female" & litter=="A_Run2" & atac_qc_primary==TRUE,
  .(cell,population=updated_celltype,gt=zygosity,nfrag=atac_nfrag,frip=FRiP_consensus,tss_score=TSS.enrichment)]
stopifnot(uniqueN(q$population)==9L,!anyDuplicated(q$cell),setequal(q$gt,c("Het","Control")))
q <- q[, .SD[between(nfrag,max(tapply(nfrag,gt,min)),min(tapply(nfrag,gt,max)))],by=population]
bins <- function(x,n) findInterval(x,unique(quantile(x,seq(0,1,length.out=n+1L))),all.inside=TRUE)
q[,depth_bin:=bins(log10(nfrag),5),by=population]
q[,quality_bin:=interaction(depth_bin,bins(frip,3),bins(tss_score,3),drop=TRUE),by=population]
weight <- function(gt) min(sum(gt=="Control"),sum(gt=="Het"))/as.numeric(table(gt)[gt])
q[,depth_w:=weight(gt),by=.(population,depth_bin)]
q[,QC_w:=weight(gt),by=.(population,quality_bin)]
stopifnot(all(is.finite(q$QC_w)),all(is.finite(q$depth_w)))
balance <- q[,.(primary_cells=sum(depth_w),QC_cells=sum(QC_w),primary_library=sum(nfrag*depth_w),
                    QC_library=sum(nfrag*QC_w)),by=.(population,gt)]
check <- dcast(balance,population~gt,value.var=c("primary_cells","QC_cells"))
stopifnot(max(abs(check$primary_cells_Control-check$primary_cells_Het))<1e-6,
          max(abs(check$QC_cells_Control-check$QC_cells_Het))<1e-6,min(check$QC_cells_Het)>0)
balance[,target_lib:=exp(mean(log(primary_library))),by=population]
put(balance,"depth_balance")
track_weights <- merge(q[,.(cell,population,gt,depth_w)],balance,by=c("population","gt"))
track_weights[,factor_for_CPM:=depth_w*target_lib/primary_library*1e6/sum(unique(balance[,.(population,target_lib)])$target_lib)]
put(track_weights[,.(cell,population,gt,factor_for_CPM)],"track_weights")
# Count unique fragment records that overlap the reference interval. PCR multiplicity is excluded.
path <- file.path(raw,"results/atac/fragments/09_relaxed_run2_all_rna.fragments.tsv.gz")
fragment_hits <- list()
for(ch in unique(as.character(seqnames(g)))){
  rec <- fread(cmd=paste("tabix",shQuote(path),shQuote(ch)),header=FALSE,select=2:4,
               col.names=c("start0","end","cell"))
  rec <- rec[cell %chin% q$cell]
  idx <- which(as.character(seqnames(g))==ch)
  h <- findOverlaps(ranges(g[idx]),IRanges(rec$start0+1L,rec$end))
  pp <- subjectHits(h); ii <- idx[queryHits(h)]
  ends_inside <- (rec$start0[pp]+1L>=start(g)[ii] & rec$start0[pp]+1L<=end(g)[ii]) |
                 (rec$end[pp]>=start(g)[ii] & rec$end[pp]<=end(g)[ii])
  fragment_hits[[ch]] <- data.table(i=ii,cell=rec$cell[pp],ends_inside)[,.(fragments=.N,end_frag=sum(ends_inside)),by=.(i,cell)]
}
obs <- merge(rbindlist(fragment_hits),q,by="cell")
celltype <- obs[,.(support=sum(depth_w),qc_support=sum(QC_w),
                  frag=sum(depth_w*fragments),qc_frag=sum(QC_w*fragments),end_frag=sum(depth_w*end_frag),
                  raw_count=sum(depth_w>0)),by=.(i,population,gt)]
celltype <- merge(celltype,balance,by=c("population","gt"))
celltype[,':='(norm=frag*target_lib/primary_library,QC_norm=qc_frag*target_lib/QC_library,
               end_norm=end_frag*target_lib/primary_library)]
pool <- celltype[,.(support=sum(support),qc_support=sum(qc_support),norm=sum(norm),
                    QC_norm=sum(QC_norm),end_norm=sum(end_norm),raw_cells=sum(raw_count)),by=.(i,gt)]
pool <- dcast(pool,i~gt,value.var=c("support","qc_support","norm","QC_norm","end_norm","raw_cells"),fill=0)
pool <- pool[data.table(i=seq_along(g)),on="i"]
for(n in setdiff(names(pool),"i")) set(pool,which(is.na(pool[[n]])),n,0)
pool[,':='(depth_support=support_Control+support_Het,quality_support=qc_support_Control+qc_support_Het,
           log2_ATAC=log2((norm_Het+2)/(norm_Control+2)),
           QC_log2=log2((QC_norm_Het+2)/(QC_norm_Control+2)),
           end_log2=log2((end_norm_Het+2)/(end_norm_Control+2)))]
pool[,eligible:=annotation$female_chromosome & depth_support>=5-1e-8 & quality_support>=3-1e-8]
pool[,direction:=fcase(!annotation$female_chromosome,"Outside female contrast",eligible & log2_ATAC <= -.5 & QC_log2<0,"Lower in Het",
                       eligible & log2_ATAC >= .5 & QC_log2>0,"Higher in Het",
                       eligible,"Below threshold",default="Low coverage")]
res <- cbind(annotation,pool)
stopifnot(identical(res$i,seq_along(g)))
res[, relaxed_effect_candidate:=eligible & abs(log2_ATAC)>=.25 & sign(log2_ATAC)==sign(QC_log2)]
res[, low_coverage_discovery:=female_chromosome & depth_support>=3-1e-8 & quality_support>=2-1e-8 &
       abs(log2_ATAC)>=.5 & sign(log2_ATAC)==sign(QC_log2)]
res[,screen_status:=fcase(direction!="Below threshold",direction,abs(log2_ATAC)<.5,"Effect below 0.5",
                         default="Direction failed quality check")]
put(res,"site_effects")
summary <- function(x) x[,.(sites=.N,promoter=sum(class=="Promoter"),enhancer=sum(class=="Enhancer"),
  transcribed=sum(class=="Transcribed"),other=sum(class=="Other"),outside_promoter_state=sum(class!="Promoter"),
  beyond_2kb_TSS=sum(distance_to_TSS_bp>2000),boundary=sum(near_NPC_boundary),
  outside_ATAC_catalog=sum(!overlaps_ATAC_catalog),ends_agree=sum(sign(log2_ATAC)==sign(end_log2)))]
groups <- list(all_ChIP=res,eligible=res[eligible==TRUE],lower=res[direction=="Lower in Het"],higher=res[direction=="Higher in Het"])
counts <- rbindlist(lapply(groups,summary),idcol="group")
put(counts,"4B_counts");print(counts)
sensitivity <- CJ(coverage=c(3,5,10),min_effect=c(.25,.5,.75))
sensitivity <- rbindlist(lapply(seq_len(nrow(sensitivity)),function(i){
  min_cells <- sensitivity$coverage[i]; effect <- sensitivity$min_effect[i]
  qc_floor <- ceiling(.6*min_cells)
  d <- res[female_chromosome & depth_support>=min_cells-1e-8 & quality_support>=qc_floor-1e-8]
  pass <- abs(d$log2_ATAC)>=effect & sign(d$log2_ATAC)==sign(d$QC_log2)
  data.table(coverage=min_cells,quality_floor=qc_floor,min_effect=effect,eligible=nrow(d),
             lower=sum(pass & d$log2_ATAC<0),higher=sum(pass & d$log2_ATAC>0),remaining=sum(!pass))
}))
put(sensitivity,"coverage_sensitivity")
print(res[, .N, by=.(canonical_motif,screen_status)])
