# Enumerate motif-centred regions within reach of any fragment from either member of the deep female pair.
suppressPackageStartupMessages({library(GenomicRanges);library(data.table);library(motifmatchr);library(TFBSTools);library(JASPAR2020);library(BSgenome.Mmusculus.UCSC.mm10)})
script <- normalizePath(sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)))
preview <- dirname(dirname(script)); project <- dirname(dirname(preview))
out <- file.path(preview,"tables","motif_regions");dir.create(out,showWarnings=FALSE)
path <- file.path(project,"study/downstream/results/atac/fragments/09_relaxed_run2_all_rna.fragments.tsv.gz")
cells <- fread(file.path(preview,"tables/reference_track_weights.tsv.gz"))[factor_for_CPM>0,cell]
model <- getMatrixByID(JASPAR2020,"MA0139.1"); genome <- BSgenome.Mmusculus.UCSC.mm10
rows <- motifs <- audit <- list()
for(ch in paste0("chr",c(1:19,"X"))){
  raw <- fread(cmd=paste("tabix",shQuote(path),ch),header=FALSE,select=2:4,col.names=c("lo","hi","cell"))[cell %chin% cells]
  if(!nrow(raw)) next
  gr <- GRanges(ch,IRanges(raw$lo+1L,raw$hi))
  seqinfo(gr) <- seqinfo(genome)[ch]
  # 200 bp covers the 150 bp half-window and complete 19 bp PWM near a fragment boundary.
  search <- reduce(trim(resize(gr,width=width(gr)+400L,fix="center")))
  hits <- unique(matchMotifs(model, search, genome=genome,bg="even",p.cutoff=5e-5,out="positions")[[1]])
  loci <- reduce(trim(resize(hits,width=301L,fix="center")),ignore.strand=TRUE)
  ov <- findOverlaps(loci,gr)
  obs <- unique(data.table(i=queryHits(ov),cell=raw$cell[subjectHits(ov)]))[,.(cells=.N),by=i]
  kept <- loci[obs[cells>=5,i]]; ids <- paste0("M_",ch,"_",start(kept),"_",end(kept))
  mo <- findOverlaps(kept,hits)
  rows[[ch]] <- data.table(site=ids,feature=as.character(kept))
  mt <- hits[subjectHits(mo)]
  motifs[[ch]] <- data.table(site=ids[queryHits(mo)],chr=ch,start=start(mt),end=end(mt),strand=as.character(strand(mt)))
  audit[[ch]] <- data.table(chr=ch,nonoverlapping_regions_with_observed_fragments=nrow(obs),at_least_five_observed_cells=length(kept))
  message(ch," -> ",length(kept))
}
fwrite(rbindlist(rows),file.path(out,"candidate_intervals.tsv.gz"),sep="\t")
fwrite(rbindlist(motifs),file.path(out,"motif_positions.tsv.gz"),sep="\t")
fwrite(rbindlist(audit),file.path(out,"search_audit.tsv"),sep="\t")
