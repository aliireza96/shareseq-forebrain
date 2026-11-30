# Depth-balanced coverage in the female litter A comparison used for Figure 4B.
suppressPackageStartupMessages({library(data.table);library(GenomicRanges)})
arg <- sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE))
out <- file.path(dirname(dirname(normalizePath(arg))),"tables")
project <- dirname(dirname(dirname(out)))
fragfile <- file.path(project,"study/downstream/results/atac/fragments/09_relaxed_run2_all_rna.fragments.tsv.gz")
peak <- fread(file.path(out,"all_CTCF_peaks_annotated.tsv.gz"))
loci <- data.table(site=c("Peak_3952","Peak_21553","Peak_1163","Peak_22630"),
                   title=c("Distal enhancer","Map1b promoter","Distal contact with Gli3","Ext1 promoter"))
d <- merge(loci,peak,by="site"); stopifnot(nrow(d)==4L,all(d$direction %in% c("Higher in Het","Lower in Het")))
g <- GRanges(d$feature); entire <- GRanges(peak$feature)
linked <- fread(file.path(out,"reference_distal_contacts.tsv.gz"))
maplink <- unique(linked[site=="Peak_3952" & gene=="Map1b",.(chr,start1,end1,start2,end2,PLAC_FDR)])
stopifnot(nrow(maplink)==1L,overlapsAny(g[d$site=="Peak_3952"],GRanges(maplink$chr,IRanges(maplink$start1+1,maplink$end1))),
          overlapsAny(g[d$site=="Peak_21553"],GRanges(maplink$chr,IRanges(maplink$start2+1,maplink$end2))))
wt <- fread(file.path(out,"reference_track_weights.tsv.gz"))[factor_for_CPM>0]
write <- function(x,n) fwrite(x,file.path(out,n),sep="\t",na="NA")
windows <- covs <- chips <- list()
for(i in seq_along(g)){
  site <- d$site[i]; chromosome <- as.character(seqnames(g[i]))
  midpoint <- 100L*round((start(g[i])+end(g[i]))/200)
  left <- midpoint-3500L; right <- midpoint+3500L; step <- 25L
  raw <- fread(cmd=paste("tabix",shQuote(fragfile),shQuote(sprintf("%s:%d-%d",chromosome,left+1L,right))),header=FALSE)
  hits <- merge(raw,wt,by.x="V4",by.y="cell")
  bins <- data.table(i=seq(left,right-step,step)); bins[,end:=i+step]
  for(arm in c("Control","Het")){
    a <- hits[gt==arm]
    weights <- a$factor_for_CPM
    intervals <- IRanges(pmax(a$V2,left)-left+1L,pmin(a$V3,right)-left)
    cov <- as.numeric(coverage(intervals,weight=weights,width=right-left))
    bins[,(arm):=colMeans(matrix(cov,nrow=step))]
  }
  covs[[i]] <- bins[,site:=site][]
  chip <- subsetByOverlaps(entire,GRanges(chromosome,IRanges(left+1L,right)))
  chips[[i]] <- data.table(site=site,left=start(chip)-1L,right=end(chip))
  windows[[i]] <- data.table(site,chr=chromosome,left,right,peak_left=start(g[i])-1L,peak_right=end(g[i]))
}
a <- fread(file.path(out,"distal_architecture_sites.tsv"))
d[a,on="site",':='(NPC_boundary=i.NPC_boundary,NPC_loop=i.NPC_anchor,contact_genes=i.contact_genes)]
write(d[,.(site,title,feature,genomic_class,chromhmm,promoter_genes,contact_genes,canonical_motif,direction,
           raw_cells_Control,raw_cells_Het,depth_support,log2_ATAC,QC_log2,NPC_boundary,NPC_loop)],"4B_locus_examples.tsv")
write(maplink,"S4_Map1b_contact.tsv")
write(rbindlist(windows),"S4_locus_windows.tsv");write(rbindlist(covs),"S4_locus_coverage.tsv")
write(rbindlist(chips),"S4_locus_ChIP.tsv")
