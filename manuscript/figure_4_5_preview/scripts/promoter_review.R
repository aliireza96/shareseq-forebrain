# Population-specific Het/control effects are taken only from the litter A female screen.
suppressPackageStartupMessages({
  library(data.table); library(GenomicRanges); library(GenomicFeatures)
  library(TxDb.Mmusculus.UCSC.mm10.knownGene); library(org.Mm.eg.db)
})
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE))
preview <- dirname(dirname(normalizePath(script)))
root <- dirname(dirname(preview))
out <- file.path(preview, "tables")
public <- file.path(root, "public_3Dgenome_4DN")
bed <- function(path) {
  x <- fread(file.path(public, path), header=FALSE, select=1:4)
  GRanges(x$V1, IRanges(x$V2+1L, x$V3), label=x$V4)
}
chip <- bed("yu_2024_forebrain/GSE200114_CTCF_ChIP_FB_e145.replicated_peaks.narrowPeak.gz")
states <- bed("gorkin_2020_chromhmm_forebrain/encode3RenChromHmmForebrainE14.bed.gz")
motif <- readRDS(file.path(root, "study/motif_screen/tables/ctcf_motif_peaks.rds"))
peaks <- GRanges(motif$peak)
ids <- sub(":", "-", motif$peak, fixed=TRUE)
supported <- motif$ctcf & overlapsAny(peaks, chip, ignore.strand=TRUE)
screen <- file.path(dirname(preview), "figure_5/ctcf_peak_locations/broader_screen")
observed <- fread(file.path(screen, "depth_balanced_site_effects.tsv.gz"))[litter=="A" & sex=="Female" & motif & chip]
eligible <- fread(file.path(out, "CTCF_motif_peak_locations.tsv"))[chip==TRUE]
txdb <- TxDb.Mmusculus.UCSC.mm10.knownGene
tss <- resize(transcripts(txdb), 1, fix="start")
windows <- suppressWarnings(resize(tss, 4001L, fix="center"))
classify <- function(g) {
  hits <- findOverlaps(resize(g, 1, fix="center"), states, ignore.strand=TRUE)
  stopifnot(!anyDuplicated(queryHits(hits)))
  state <- rep(NA_character_, length(g))
  state[queryHits(hits)] <- states$label[subjectHits(hits)]
  data.table(state=state, tss=overlapsAny(g, windows, ignore.strand=TRUE))
}
chip_ann <- classify(chip)
atac <- classify(peaks)
atac[, feature:=ids]
index <- match(eligible$feature, ids)
stopifnot(!anyNA(index), identical(atac$state[index], eligible$chromhmm),
          identical(atac$tss[index], eligible$within_2kb_TSS))
sets <- list("WT forebrain ChIP"=chip_ann, "Entire ATAC catalog"=atac,
             "Catalog with motif + ChIP"=atac[supported],
             "Any female pair coverage"=atac[feature %in% observed$feature],
             "Five weighted cells in a population"=atac[feature %in% observed[pooled_cells>=5-1e-8,feature]],
             "Eligible after QC matching"=atac[index],
             "Lower in Het"=atac[index[eligible$populations_lower>0]],
             "Higher in Het"=atac[index[eligible$populations_higher>0]])
audit <- rbindlist(lapply(sets,function(x) x[,.(peaks=.N,promoter=sum(startsWith(state,"Pr-"),na.rm=TRUE),
  enhancer=sum(startsWith(state,"En-"),na.rm=TRUE),unannotated=sum(is.na(state)), within_2kb_TSS=sum(tss))]), idcol="set")
audit[, promoter_percent:=round(100*promoter/peaks,2)]
fwrite(audit,file.path(out,"promoter_coverage_audit.tsv"),sep="\t")
print(audit)

# Include every promoter-state candidate, including sites without a mapped transcript start.
a <- fread(file.path(out,"female_ATAC_candidates.tsv"))[chip & motif & startsWith(chromhmm,"Pr-")]
g <- fread(file.path(out,"female_candidate_gene_evidence.tsv.gz"))[chip & motif & promoter==TRUE,
    .(feature,population,gene,RNA_rank_effect,RNA_cell_FDR)]
result <- merge(a,g,by=c("feature","population"),all.x=TRUE)
key <- intersect(na.omit(unique(result$gene)), AnnotationDbi::keys(org.Mm.eg.db, keytype="SYMBOL"))
names_full <- AnnotationDbi::mapIds(org.Mm.eg.db,keys=key,column="GENENAME",keytype="SYMBOL",multiVals="first")
result[, gene_name:=unname(names_full[gene])]
result[, direction:=ifelse(log2_ATAC>0,"Higher in Het","Lower in Het")]
result <- result[,.(gene,gene_name,population,feature,direction,log2_ATAC,QC_log2,pooled_cells,
                     RNA_rank_effect,RNA_cell_FDR,chromhmm,all_promoter_genes=promoters,contact_genes=contacts)]
setorder(result,direction,gene,population,feature,na.last=TRUE)
stopifnot(uniqueN(result[direction=="Lower in Het",feature])==293,uniqueN(result[direction=="Higher in Het",feature])==200)
fwrite(result,file.path(out,"promoter_genes_all.tsv"),sep="\t",na="NA")
print(result[,.(sites=uniqueN(feature),genes=uniqueN(na.omit(gene)),assigned_sites=uniqueN(feature[!is.na(gene)])),by=direction])
# Gene-level browsing view; GO labels describe published annotations for each gene.
go_labels <- c("GO:0022008"="neurogenesis","GO:0042063"="gliogenesis","GO:0030182"="neuron differentiation",
               "GO:0006325"="chromatin organization","GO:0007049"="cell cycle","GO:0007155"="cell adhesion",
               "GO:0007219"="Notch signaling","GO:0007409"="axonogenesis","GO:0007062"="sister chromatid cohesion")
go <- as.data.table(AnnotationDbi::select(org.Mm.eg.db,keys=names(go_labels),columns="SYMBOL",keytype="GOALL"))
go <- unique(go[SYMBOL %in% key, .(gene=SYMBOL,term=unname(go_labels[GOALL]))])
collapse <- function(x) paste(sort(unique(x)),collapse=", ")
browse <- result[!is.na(gene),.(
  gene_name=gene_name[1],distinct_peaks=uniqueN(feature),
  lower_in=collapse(population[direction=="Lower in Het"]),higher_in=collapse(population[direction=="Higher in Het"]),
  RNA_lower_cell_FDR_lt_0.05=collapse(population[which(RNA_cell_FDR<.05 & RNA_rank_effect<0)]),
  RNA_higher_cell_FDR_lt_0.05=collapse(population[which(RNA_cell_FDR<.05 & RNA_rank_effect>0)])),by=gene]
browse[go[,.(selected_GO_annotations=collapse(term)),by=gene],on="gene",selected_GO_annotations:=i.selected_GO_annotations]
setorder(browse,gene);fwrite(browse,file.path(out,"promoter_genes_index.tsv"),sep="\t",na="NA")
