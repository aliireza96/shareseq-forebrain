# GO Biological Process overrepresentation conditional on coverage and promoter assignment.
suppressPackageStartupMessages({library(data.table);library(org.Mm.eg.db);library(GO.db)})
arg <- sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE))
out <- file.path(dirname(dirname(normalizePath(arg))),"tables")
if ("--motif-regions" %in% commandArgs(trailingOnly=TRUE)) {
  out <- file.path(out,"motif_regions")
  d <- fread(file.path(out,"motif_region_results.tsv.gz"))[scope=="Measurable" & startsWith(annotation,"Promoter")]
} else {
  d <- fread(file.path(out,"all_CTCF_peaks_annotated.tsv.gz"))[eligible & genomic_class=="Promoter"]
}
# Keep every transcript start within the promoter window, including shared promoters.
idx <- d[!is.na(promoter_genes),.(gene=trimws(unlist(strsplit(promoter_genes,",",fixed=TRUE)))),
         by=.(site,feature,direction,log2_ATAC,QC_log2,depth_support)]
db <- org.Mm.eg.db
all_symbols <- intersect(unique(idx$gene),AnnotationDbi::keys(db,keytype="SYMBOL"))
map <- as.data.table(AnnotationDbi::select(db,keys=all_symbols,columns=c("GOALL","ONTOLOGYALL"),keytype="SYMBOL"))
map <- unique(map[ONTOLOGYALL=="BP" & !is.na(GOALL),.(gene=SYMBOL,go=GOALL)])
universe <- unique(map$gene)
sets <- split(map$gene,map$go); sets <- sets[lengths(sets)>=10 & lengths(sets)<=500]
terms <- AnnotationDbi::mapIds(GO.db,names(sets),column="TERM",keytype="GOID",multiVals="first")
results <- lapply(c("Lower in Het","Higher in Het"),function(arm){
  hits <- intersect(unique(idx[direction==arm,gene]),universe)
  overlap <- lapply(sets,intersect,y=hits)
  k <- lengths(overlap); m <- lengths(sets); N <- length(universe); n <- length(hits)
  data.table(direction=arm,GO=names(sets),term=unname(terms[names(sets)]),hits=k,foreground=n,
             background_hits=m,background=N,fold=(k/n)/(m/N),p=phyper(k-1,m,N-m,n,lower.tail=FALSE),
             genes=vapply(overlap,function(z) paste(sort(z),collapse=", "),character(1)))
})
res <- rbindlist(results);res[,FDR:=p.adjust(p,"BH")];res[,within_direction_FDR:=p.adjust(p,"BH"),by=direction]
setorder(res,FDR,p,GO);fwrite(res,file.path(out,"promoter_GO_BP.tsv.gz"),sep="\t")
fwrite(res[,head(.SD,20L),by=direction],file.path(out,"promoter_GO_top_terms.tsv"),sep="\t")
fwrite(idx[order(gene,site)],file.path(out,"promoter_GO_gene_universe.tsv.gz"),sep="\t")
print(res[,.(N=unique(background),n=unique(foreground),terms=.N,significant=sum(FDR<.05)),by=direction])
print(res[,head(.SD,4),by=direction][,.(direction,term,hits,fold,FDR)])

# Sensitivity to variation in coverage and number of potentially informative promoter peaks per gene.
# Under the null, genes can exchange direction labels within the same stratum.
strata <- unique(idx[gene %chin% universe,.(gene,site,depth_support)])[
  ,.(n_peaks=.N,mean_support=mean(depth_support)),by=gene]
strata[,peak_group:=pmin(n_peaks,3L)]
strata[,coverage_group:=findInterval(mean_support,unique(quantile(mean_support,0:4/4)),all.inside=TRUE),by=peak_group]
strata[,stratum:=.GRP,by=.(peak_group,coverage_group)]
strata <- strata[match(universe,gene)]
stopifnot(identical(strata$gene,universe))
population_counts <- tabulate(strata$stratum)
set_strata <- lapply(sets,function(s) tabulate(strata$stratum[match(s,universe)],nbins=length(population_counts)))
stratified_tail <- function(term_counts,hit_counts,observed){
  prob <- 1
  for(i in which(term_counts>0 & hit_counts>0)){
    draws <- 0:min(term_counts[i],hit_counts[i])
    f <- dhyper(draws,term_counts[i],population_counts[i]-term_counts[i],hit_counts[i])
    if(length(prob)==1L) prob <- f else prob <- as.numeric(convolve(prob,rev(f),type="open"))
  }
  if(observed==0L) return(1)
  min(1,sum(pmax(0,prob[seq_along(prob)>observed])))
}
conditional <- rbindlist(lapply(unique(res$direction),function(arm){
  foreground <- intersect(idx[direction==arm,gene],universe)
  h <- tabulate(strata$stratum[strata$gene %chin% foreground],nbins=length(population_counts))
  stats <- res[direction==arm]
  stats[,expected:=vapply(set_strata[GO],function(m) sum(m*h/population_counts),numeric(1))]
  stats[,coverage_adjusted_p:=mapply(stratified_tail,set_strata[GO],hits,MoreArgs=list(hit_counts=h),
                                     SIMPLIFY=TRUE,USE.NAMES=FALSE)]
  stats[,.(direction,GO,term,hits,expected,coverage_adjusted_fold=hits/expected,p,FDR,coverage_adjusted_p)]
}))
conditional[,coverage_adjusted_FDR:=p.adjust(coverage_adjusted_p,"BH")]
setorder(conditional,coverage_adjusted_p)
fwrite(conditional,file.path(out,"promoter_GO_coverage_sensitivity.tsv.gz"),sep="\t")
