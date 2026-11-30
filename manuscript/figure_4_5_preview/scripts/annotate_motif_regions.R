suppressPackageStartupMessages({library(data.table);library(GenomicRanges);library(ChIPseeker);library(TxDb.Mmusculus.UCSC.mm10.knownGene)})
script <- normalizePath(sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)))
preview <- dirname(dirname(script)); out <- file.path(preview,"tables/motif_regions")
pub <- file.path(dirname(dirname(preview)),"public_3Dgenome_4DN/yu_2024_forebrain")
bed <- function(file) {d <- fread(file,header=FALSE,select=1:3);GRanges(d$V1,IRanges(d$V2+1,d$V3))}
a <- fread(file.path(out,"reference_site_effects.tsv.gz")); g <- GRanges(a$feature);g$site <- a$site
stopifnot(all(a$canonical_motif),!anyDuplicated(g$site))
p <- bed(file.path(pub,"GSE200114_CTCF_ChIP_FB_e145.replicated_peaks.narrowPeak.gz"))
alt <- bed(file.path(pub,"GSE200114_e14.5_FB_CTCT_ChIP_replicated_peaks.narrowPeak.gz"))
a[,primary_WT_peak:=overlapsAny(g,p)];a[,alternative_WT_peak:=overlapsAny(g,alt)]
a[,WT_overlap:=ifelse(primary_WT_peak | alternative_WT_peak,"Reported WT peak","No reported WT peak")]
d <- as.data.table(as.data.frame(annotatePeak(g,TxDb=TxDb.Mmusculus.UCSC.mm10.knownGene,level="transcript",tssRegion=c(-2000,2000),verbose=FALSE)))
a[d,on="site",annotation:=as.character(i.annotation)]
stopifnot(!anyNA(a$annotation))
a[,off_WT_distance_bp:=NA_integer_]
h <- distanceToNearest(g,reduce(c(p,alt)));a[queryHits(h),off_WT_distance_bp:=mcols(h)$distance]
blackpath <- file.path(preview,"reference/mm10-blacklist.v2.bed.gz")
a[,in_blacklist:=overlapsAny(g,bed(blackpath))]
a[,scope:=fifelse(in_blacklist,"Excluded blacklist",fifelse(eligible,"Measurable","Below coverage"))]
fwrite(a,file.path(out,"motif_region_results.tsv.gz"),sep="\t",na="NA")
counts <- a[scope=="Measurable",.N,by=.(WT_overlap,direction)]
fwrite(counts,file.path(out,"motif_region_counts.tsv"),sep="\t");print(counts)
gains <- a[scope == "Measurable" & direction == "Higher in Het" & WT_overlap == "No reported WT peak",
           .(site, feature, annotation, promoter_genes, distance_to_TSS_bp, chromhmm,
             off_WT_distance_bp, log2_ATAC, QC_log2, depth_support, quality_support,
             raw_cells_Control, raw_cells_Het, primary_WT_peak, alternative_WT_peak)]
setorder(gains, -depth_support, site)
fwrite(gains, file.path(out, "gains_outside_WT.tsv"), sep="\t", na="NA")
print(a[scope=="Measurable" & WT_overlap=="No reported WT peak" & direction=="Higher in Het" & !is.na(promoter_genes)][order(-depth_support)][1:60,.(site,promoter_genes,depth_support,log2_ATAC,QC_log2,end_log2,off_WT_distance_bp)])
