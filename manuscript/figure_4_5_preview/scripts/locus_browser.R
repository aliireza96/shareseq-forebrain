# Generate browser tracks directly from the litter A female RG1 fragments (mm10, 0-based intervals).
suppressPackageStartupMessages({
  library(data.table); library(GenomicRanges); library(GenomicFeatures)
  library(TxDb.Mmusculus.UCSC.mm10.knownGene); library(org.Mm.eg.db)
})
script <- sub("^--file=", "", grep("^--file=",commandArgs(),value=TRUE))
preview <- dirname(dirname(normalizePath(script)))
root <- dirname(dirname(preview)); out <- file.path(preview, "tables")
public <- file.path(root, "public_3Dgenome_4DN/yu_2024_forebrain")
down <- file.path(root, "study/downstream")
frags <- file.path(down,"results/atac/fragments/09_relaxed_run2_all_rna.fragments.tsv.gz")
chip <- fread(file.path(public,"GSE200114_CTCF_ChIP_FB_e145.replicated_peaks.narrowPeak.gz"),header=FALSE,select=1:3)
marks <- fread(text="locus|site|feature
Zbtb20|Proximal|chr16-42875004-42876010
Sox11|Promoter|chr12-27342026-27343687
Spred1|Distal contact|chr2-116975303-116976228
Spred1|Promoter|chr2-117120182-117121325",sep="|")
marks[,c("chr","left","right"):=tstrsplit(feature,"-",fixed=TRUE)]
marks[, ':='(left=as.integer(left)-1L,right=as.integer(right))]
af <- fread(file.path(out,"female_ATAC_candidates.tsv"))[litter=="A" & sex=="Female" & population=="RG1" & motif & chip]
marks[af,on="feature",effect:=i.log2_ATAC]
stopifnot(!anyNA(marks$effect))
ref <- fread(file.path(out,"reference_site_effects.tsv.gz"))[site=="Peak_3952"]
stopifnot(nrow(ref)==1L,ref$class=="Enhancer",ref$direction=="Higher in Het")
ref_range <- GRanges(ref$feature)
marks <- rbind(marks,data.table(locus="Map1b/Bdp1",site="Enhancer",feature=sub(":","-",ref$feature),
  chr=as.character(seqnames(ref_range)),left=start(ref_range)-1L,right=end(ref_range),effect=ref$log2_ATAC))
pweights <- fread(file.path(out,"reference_track_weights.tsv.gz"))[factor_for_CPM>0]
regions <- marks[,.(chr=chr[1],left=floor(min(left)/1000)*1000 - 3000,
                     right=ceiling(max(right)/1000)*1000+3000),by=locus]
regions[locus=="Spred1", ':='(left=116958000,right=117190000)]
q <- fread(file.path(down,"telencephalon_ATAC_analysis/qc/telencephalon_ATAC_per_cell_QC.tsv.gz"))[
  sex=="Female" & litter=="A_Run2" & updated_celltype=="RG1" & atac_qc_primary==TRUE]
q <- q[between(atac_nfrag,max(tapply(atac_nfrag,zygosity,min)),min(tapply(atac_nfrag,zygosity,max)))]
q[,bin:=findInterval(log10(atac_nfrag),unique(quantile(log10(atac_nfrag),seq(0,1,length.out=6))),all.inside=TRUE)]
n <- dcast(q, bin~zygosity, value.var="cell",fun.aggregate=length)
q <- merge(q, n[,.(bin,target=pmin(Control,Het))],by="bin")[target>0]
q[,w:=target/.N,by=.(zygosity,bin)]
stopifnot(!anyDuplicated(q$cell), abs(sum(q[zygosity=="Het",w])-sum(q[zygosity=="Control",w]))<1e-6)
bins <- peak_support <- chip_tracks <- list()
for(i in seq_len(nrow(regions))) {
  r <- regions[i]; step <- if(r$locus=="Spred1") 100L else 25L
  cmd <- paste("tabix",shQuote(frags),shQuote(sprintf("%s:%d-%d",r$chr,r$left+1,r$right)))
  fragments <- fread(cmd=cmd,header=FALSE)
  pooled <- r$locus=="Map1b/Bdp1"
  weights <- if(pooled) pweights[,.(V4=cell,zygosity=gt,w=factor_for_CPM)] else q[,.(V4=cell,zygosity,w)]
  local <- merge(fragments,weights,by="V4")
  profile <- data.table(locus=r$locus,chr=r$chr,left=seq(r$left,r$right-step,step))
  profile[,right:=left+step]
  for(gt in c("Control","Het")){
    a <- local[zygosity==gt]
    # coverage uses 1-based inclusive ranges after clipping half-open BED intervals.
    interval <- IRanges(pmax(r$left,a$V2)-r$left+1L,pmin(r$right,a$V3)-r$left)
    cov <- as.numeric(coverage(interval,weight=a$w,width=r$right-r$left))
    scale <- if(pooled) 1 else 1e6/sum(q[zygosity==gt,w*atac_nfrag])
    profile[,(gt):=colMeans(matrix(cov,nrow=step))*scale]
    for(k in which(marks$locus==r$locus)){
      hits <- a[V2<marks$right[k] & V3>marks$left[k]]
      peak_support[[length(peak_support)+1L]] <- data.table(feature=marks$feature[k],genotype=gt,
        contributing_cells=uniqueN(hits$V4),fragments=nrow(hits))
    }
  }
  bins[[i]] <- profile
  chip_tracks[[i]] <- chip[V1==r$chr & V2<r$right & V3>r$left,.(locus=r$locus,chr=V1,left=V2,right=V3)]
}
# Show one focal transcript per locus, selected by proximity of its start to the annotated promoter peak.
txdb <- TxDb.Mmusculus.UCSC.mm10.knownGene
by_gene <- transcriptsBy(txdb,by="gene"); by_tx <- exonsBy(txdb,by="tx")
local_genes <- setdiff(regions$locus,"Map1b/Bdp1")
entrez <- AnnotationDbi::mapIds(org.Mm.eg.db,keys=local_genes,column="ENTREZID",keytype="SYMBOL",multiVals="first")
exons <- lapply(local_genes,function(gene) {
  tx <- by_gene[[entrez[[gene]]]]
  p <- marks[locus==gene & site!="Distal contact"]; loc <- mean(c(p$left+1,p$right))
  tx <- tx[as.character(seqnames(tx))==p$chr]
  anchor <- start(resize(tx,1,fix="start"))
  if(gene=="Spred1") loc <- 117121374L
  chosen <- tx[order(abs(anchor-loc),-width(tx),tx$tx_id)[1]]
  e <- by_tx[[as.character(chosen$tx_id)]]
  data.table(locus=gene,tx_id=chosen$tx_id,chr=as.character(seqnames(e)),strand=as.character(strand(e)),
             left=start(e)-1L,right=end(e))
})
loops <- fread(file.path(public,"GSE200114_e14.5_FB_combined_downsampled_MAPS_call.bedpe.gz"))
d <- marks[locus=="Spred1" & site=="Distal contact"]
p <- marks[locus=="Spred1" & site=="Promoter"]
link <- loops[chr1==d$chr & chr2==p$chr & start1<d$right & end1>d$left & start2<p$right & end2>p$left]
stopifnot(nrow(link)==1L, link$start2 < 117121374L, link$end2 >= 117121374L)
write <- function(x,file) fwrite(x,file.path(out,paste0("browser_",file,".tsv")),sep="\t")
write(rbindlist(bins),"coverage"); write(marks,"sites"); write(rbindlist(peak_support),"support")
write(rbindlist(chip_tracks),"chip"); write(rbindlist(exons),"focal_exons"); write(link,"Spred1_contact")
state <- fread(file.path(root,"public_3Dgenome_4DN/gorkin_2020_chromhmm_forebrain/encode3RenChromHmmForebrainE14.bed.gz"),
               header=FALSE,select=1:4)
region <- regions[locus=="Map1b/Bdp1"]
write(state[V1==region$chr & V2<region$right & V3>region$left,
            .(left=V2,right=V3,state=V4)],"enhancer_states")
print(rbindlist(peak_support)); print(link[,.(chr1,start1,end1,start2,end2)])
