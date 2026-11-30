suppressPackageStartupMessages({library(data.table);library(GenomicRanges);library(GenomicFeatures);library(TxDb.Mmusculus.UCSC.mm10.knownGene);library(org.Mm.eg.db);library(TFBSTools);library(JASPAR2020);library(motifmatchr);library(BSgenome.Mmusculus.UCSC.mm10)})
script <- normalizePath(sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)))
p <- dirname(dirname(script)); t <- file.path(p,"tables"); out <- file.path(t,"proposal");dir.create(out,showWarnings=FALSE)
r <- fread(file.path(t,"all_CTCF_peaks_annotated.tsv.gz"))
nr <- fread(file.path(t,"motif_regions/reference_site_effects.tsv.gz"))
sites <- rbindlist(list(r,nr),fill=TRUE)[site %chin% c("Peak_45783","Peak_3952","Peak_21553","Peak_43162","Peak_20162","Peak_26855","M_chr13_48260750_48261050","M_chr10_109010448_109010956")]
stopifnot(nrow(sites)==8L,all(sites$canonical_motif))
gt <- GRanges(sites$feature)
motif <- getMatrixByID(JASPAR2020,"MA0139.1")
pos <- matchMotifs(motif,gt,genome=BSgenome.Mmusculus.UCSC.mm10,bg="even",p.cutoff=5e-5,out="positions")[[1L]]
ov <- findOverlaps(gt,pos,ignore.strand=TRUE)
stopifnot(setequal(queryHits(ov),seq_along(gt)))
m <- pos[subjectHits(ov)]
fwrite(data.table(site=sites$site[queryHits(ov)],chr=as.character(seqnames(m)),left=start(m)-1L,right=end(m),strand=as.character(strand(m))),file.path(out,"motif_ticks.tsv"),sep="\t")
txdb <- TxDb.Mmusculus.UCSC.mm10.knownGene; by_gene <- transcriptsBy(txdb,by="gene"); exons <- exonsBy(txdb,by="gene");tx <- unlist(by_gene,use.names=FALSE)
genes <- rep(names(by_gene),lengths(by_gene))
hz <- findOverlaps(resize(gt,width(gt)+4000L,fix="center"),tx)
ids <- unique(genes[subjectHits(hz)])
target <- c("Zbtb20","4932412D23Rik","Id4","A330033J07Rik","Map1b","Bdp1","Nfix","Spred1")
ids <- union(ids,unname(AnnotationDbi::mapIds(org.Mm.eg.db,target,"ENTREZID","SYMBOL",multiVals="first")))
sy <- AnnotationDbi::mapIds(org.Mm.eg.db,ids,"SYMBOL","ENTREZID",multiVals="first")
rows <- starts <- list()
for(id in ids){
  a <- tx[genes==id]; e <- reduce(exons[[id]])
  if(!length(e)||is.na(sy[id])) next
  rows[[id]] <- data.table(gene=unname(sy[id]),chr=as.character(seqnames(e)),strand=as.character(strand(e)),left=start(e)-1L,right=end(e))
  starts[[id]] <- unique(data.table(gene=unname(sy[id]),chr=as.character(seqnames(a)),strand=as.character(strand(a)),
                              start5=ifelse(as.character(strand(a))=="+",start(a)-1,end(a)-1)))
}
fwrite(rbindlist(rows),file.path(out,"gene_exons.tsv"),sep="\t")
fwrite(rbindlist(starts),file.path(out,"transcript_starts.tsv"),sep="\t")
print(rbindlist(rows)[,.(lo=min(left),hi=max(right),strand=strand[1L]),by=gene])
