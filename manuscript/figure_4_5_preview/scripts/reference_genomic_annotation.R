# Annotate the complete public peak set once. All comparison groups inherit these assignments.
suppressPackageStartupMessages({
  library(data.table); library(ChIPseeker); library(GenomicRanges)
  library(TxDb.Mmusculus.UCSC.mm10.knownGene)
})
script <- sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE))
out <- file.path(dirname(dirname(normalizePath(script))),"tables")
alternate <- "--alternate-only" %in% commandArgs(trailingOnly=TRUE)
if (alternate) out <- file.path(out,"alternate_reference")
d <- fread(file.path(out,"reference_site_effects.tsv.gz"))
stopifnot(nrow(d)==(if (alternate) 3327L else 59365L),!anyDuplicated(d$site))
g <- GRanges(d$feature); g$site <- d$site
anno <- as.data.table(as.data.frame(annotatePeak(g,TxDb=TxDb.Mmusculus.UCSC.mm10.knownGene,
                     level="transcript",tssRegion=c(-2000,2000),verbose=FALSE)))
stopifnot(!anyDuplicated(anno$site),setequal(d$site,anno$site))
anno[,annotation:=as.character(annotation)]
anno[,genomic_class:=fcase(startsWith(annotation,"Promoter"),"Promoter",grepl("UTR|^Exon",annotation),"Exon / UTR",
                           startsWith(annotation,"Intron"),"Intron",startsWith(annotation,"Downstream"),"Downstream",
                           grepl("Intergenic",annotation),"Intergenic",default=NA_character_)]
stopifnot(!anyNA(anno$genomic_class))
d[anno,on="site",':='(genomic_class=i.genomic_class,genomic_annotation=i.annotation,
                      nearest_Entrez=i.geneId,ChIPseeker_TSS_distance=i.distanceToTSS)]
fwrite(d,file.path(out,"all_CTCF_peaks_annotated.tsv.gz"),sep="\t",na="NA")
sets <- list(Public=d,Eligible=d[eligible==TRUE],Lower=d[direction=="Lower in Het"],
             Higher=d[direction=="Higher in Het"],Remaining=d[direction=="Below threshold"])
counts <- rbindlist(lapply(sets,function(s)s[,.(count=.N,percent=100*.N/nrow(s)),by=genomic_class]),idcol="group")
fwrite(counts,file.path(out,"ChIPseeker_annotation_counts.tsv"),sep="\t")
print(dcast(counts,group~genomic_class,value.var="count",fill=0L))
