# Run with Rscript. Positive bars are ATAC fragment ends; peak support counts overlapping fragments.
suppressPackageStartupMessages(library(data.table))
out <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE))))
out <- dirname(out)
root <- dirname(dirname(out))
down <- file.path(root,"study/downstream")
frags <- file.path(down,"results/atac/fragments/09_relaxed_run2_all_rna.fragments.tsv.gz")
qc <- fread(file.path(down,"telencephalon_ATAC_analysis/qc/telencephalon_ATAC_per_cell_QC.tsv.gz"))[
  sex == "Female" & litter == "A_Run2" & atac_qc_primary == TRUE]
chip <- fread(file.path(root,"public_3Dgenome_4DN/yu_2024_forebrain/GSE200114_CTCF_ChIP_FB_e145.replicated_peaks.narrowPeak.gz"),header=FALSE,select=1:3)
rows <- data.table(title=c("Spred1 promoter","Spred1 contact","Zbtb20 promoter","Nol4 promoter"),
  feature=c("chr2-117120182-117121325","chr2-116975303-116976228","chr16-42875004-42876010","chr18-23041271-23042003"),
  scope=c("RG1","RG1","MGE-CIN (Lhx6+)","RG1"))
prefix <- "track_"
use_fragment_coverage <- "--directions" %in% commandArgs(trailingOnly=TRUE)
if (use_fragment_coverage) {
  rows <- rbind(data.table(title=c("Zbtb20", "Csnk1g2"), scope="RG1",
                           feature=c("chr16-42875004-42876010", "chr10-80621966-80622900")),
                rows[title %in% c("Spred1 promoter", "Spred1 contact")])
  prefix <- "direction_track_"
}
rows[,c("bed_chrom","bed_start","bed_end"):=tstrsplit(feature,"-",fixed=TRUE)]
rows[, `:=`(bed_start=as.integer(bed_start)-1L, bed_end=as.integer(bed_end))]
support <- list()
profiles <- list(); chip_regions <- list()
for(i in seq_len(nrow(rows))) {
  q <- rows[i]; center <- floor(mean(c(q$bed_start,q$bed_end))/100)*100
  a <- center-2500; b <- center+2500; breaks <- seq(a,b,100)
  frag <- fread(cmd=paste("tabix",shQuote(frags),shQuote(sprintf("%s:%d-%d",q$bed_chrom,a+1,b))),header=FALSE)
  cells <- copy(qc[updated_celltype == q$scope])
  cells <- cells[atac_nfrag >= max(tapply(atac_nfrag,zygosity,min)) & atac_nfrag <= min(tapply(atac_nfrag,zygosity,max))]
  cuts <- unique(quantile(log10(cells$atac_nfrag),seq(0,1,length.out=6)))
  cells[, bin := findInterval(log10(atac_nfrag),cuts,all.inside=TRUE)]
  ns <- dcast(cells,bin ~ zygosity,fun.aggregate=length,value.var="cell")
  ns[, target := pmin(Control,Het)]
  cells <- merge(cells,ns,by="bin")
  cells[, w := target / .N, by=.(bin,zygosity)]
  cells <- cells[w>0]
  profile <- list()
  for(gt in c("Control","Het")) {
    grp <- cells[zygosity == gt]
    local <- merge(frag,grp[,.(V4=cell,w)],by="V4")
    hits <- local[V2 < q$bed_end & V3 > q$bed_start]
    support[[length(support)+1]] <- data.table(peak=q$feature,population=q$scope,genotype=gt,
       eligible_cells=nrow(grp),cells_with_fragment=uniqueN(hits$V4),unique_fragments=nrow(hits))
    tags <- rbind(local[,.(pos=V2,w)],local[,.(pos=V3-1L,w)])[pos >= a & pos < b]
    idx <- floor((tags$pos-a)/100)+1L
    counts <- numeric(50)
    if(length(idx)){v <- tapply(tags$w, idx, sum); counts[as.integer(names(v))] <- as.numeric(v)}
    if (use_fragment_coverage) {
      # Mean fragment coverage in half-open 100-bp bins. A spanning fragment
      # contributes to every base it covers, even when both ends lie outside a bin.
      counts <- vapply(breaks[-length(breaks)], function(left) {
        overlap <- pmax(0, pmin(local$V3, left+100L) - pmax(local$V2, left))
        sum(local$w * overlap) / 100
      }, numeric(1))
    }
    profile[[gt]] <- 1e6*counts/sum(grp$w*grp$atac_nfrag)
  }
  profiles[[i]] <- data.table(region=q$title, population=q$scope, chromosome=q$bed_chrom, left=breaks[-length(breaks)], right=breaks[-1], peak_left=q$bed_start, peak_right=q$bed_end,Control=profile$Control, Het=profile$Het)
  chip_regions[[i]] <- chip[V1==q$bed_chrom & V2<b & V3>a,.(region=q$title,left=V2,right=V3)]
}
save_track <- function(x, name) fwrite(rbindlist(x), file.path(out, "tables", paste0(prefix, name)), sep="\t")
save_track(profiles, "bins.tsv")
save_track(chip_regions, "ChIP_intervals.tsv")
save_track(support, "support.tsv")
