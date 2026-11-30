# Link candidate reference sites to transcript starts across published 10-kb forebrain PLAC-seq anchors.
suppressPackageStartupMessages({
  library(data.table);library(GenomicRanges);library(GenomicFeatures)
  library(TxDb.Mmusculus.UCSC.mm10.knownGene);library(org.Mm.eg.db)
})
script <- sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE))
out <- file.path(dirname(dirname(normalizePath(script))),"tables")
root <- dirname(dirname(dirname(out)))
assessed <- fread(file.path(out,"all_CTCF_peaks_annotated.tsv.gz"))[eligible==TRUE]
a <- assessed[direction %in% c("Lower in Het","Higher in Het")]
expected <- fread(file.path(out,"reference_4B_counts.tsv.gz"))
stopifnot(!anyDuplicated(a$site),nrow(a)==expected[group %in% c("lower","higher"),sum(sites)])
g <- GRanges(assessed$feature)
loop <- fread(file.path(root,"public_3Dgenome_4DN/yu_2024_forebrain/GSE200114_e14.5_FB_combined_downsampled_MAPS_call.bedpe.gz"))
one <- GRanges(loop$chr1, IRanges(loop$start1+1L,loop$end1))
two <- GRanges(loop$chr2, IRanges(loop$start2+1L,loop$end2))
tx <- transcriptsBy(TxDb.Mmusculus.UCSC.mm10.knownGene,by="gene")
ent <- rep(names(tx),lengths(tx))
syms <- AnnotationDbi::mapIds(org.Mm.eg.db,unique(ent),"SYMBOL","ENTREZID",multiVals="first")
tss <- resize(unlist(tx,use.names=FALSE),1,fix="start")
side <- function(x,y){
  h<-findOverlaps(g,x); j<-findOverlaps(tss,y,ignore.strand=TRUE)
  sites<-data.table(site=assessed$site[queryHits(h)],id=subjectHits(h))
  genes<-unique(data.table(gene=unname(syms[ent[queryHits(j)]]),tss=start(tss)[queryHits(j)],id=subjectHits(j)))
  merge(sites,genes,by="id",allow.cartesian=TRUE)[!is.na(gene)]
}
linked<-unique(rbind(side(one,two),side(two,one)))
linked<-merge(linked,loop[,.(id=.I,chr=chr1,start1,end1,start2,end2,PLAC_FDR=fdr)],by="id")
fwrite(linked,file.path(out,"reference_distal_contacts.tsv.gz"),sep="\t")
d<-merge(a,linked[,.(contacts=paste(sort(unique(gene)),collapse=", ")),by=site],by="site",all.x=TRUE)
d<-d[class=="Enhancer" & distance_to_TSS_bp>2000 & !is.na(contacts) & sign(end_log2)==sign(log2_ATAC)]
setorder(d,-depth_support)
print(head(d[,.(site,feature,chromhmm,contacts,depth_support,log2_ATAC,QC_log2,near_NPC_boundary)],18))
all_candidates <- merge(a,linked[,.(contact_genes=paste(sort(unique(gene)),collapse=", ")),by=site],
                        by="site",all.x=TRUE)
all_candidates[,min_abs_effect:=pmin(abs(log2_ATAC),abs(QC_log2))]
setorder(all_candidates,direction,-depth_support,-min_abs_effect)
browse <- all_candidates[,.(site,feature,direction,genomic_class,genomic_annotation,canonical_motif,chromhmm,class,distance_to_TSS_bp,promoter_genes,contact_genes,
             near_NPC_boundary,overlaps_ATAC_catalog,raw_cells_Control,raw_cells_Het,depth_support,quality_support,
             log2_ATAC,QC_log2,end_log2)]
fwrite(browse,file.path(out,"4B_all_candidate_locations.tsv"),sep="\t",na="NA")
gindex <- browse[genomic_class=="Promoter" & !is.na(promoter_genes),.(gene=trimws(unlist(strsplit(promoter_genes,",",fixed=TRUE)))),
                 by=.(site,feature,direction,log2_ATAC,QC_log2,depth_support)]
key <- intersect(unique(gindex$gene),AnnotationDbi::keys(org.Mm.eg.db,keytype="SYMBOL"))
desc <- AnnotationDbi::mapIds(org.Mm.eg.db,key,column="GENENAME",keytype="SYMBOL",multiVals="first")
gindex[,gene_name:=unname(desc[gene])]
setcolorder(gindex,c("gene","gene_name"));setorder(gindex,gene,site)
fwrite(gindex,file.path(out,"4B_promoter_genes.tsv"),sep="\t",na="NA")
print(gindex[,.(distinct_genes=uniqueN(gene),assigned_promoter_sites=uniqueN(site)),by=direction])
