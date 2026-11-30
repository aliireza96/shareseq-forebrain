# Depth-matched RNA ranks from the litter A female pair. Correct across all eligible genes per population.
female_pair_rna <- function(project) {
  md <- fread(file.path(project,"study/figure_inputs/figure_3/all_cell_types/data/atlas_weights.tsv.gz"))[litter=="A_Run2" & sex=="Female"]
  obj <- readRDS(file.path(project,"study/downstream/results/objects/01_run2_raw_relaxed.rds"))
  x <- LayerData(obj,assay="RNA",layer="counts")[,md$barcode]; total <- Matrix::colSums(x)
  rna <- list()
  for(pop in unique(md$umap_label)){
   ix <- which(md$umap_label==pop); m <- md[ix]
   cs <- x[,ix]; expr <- cs %*% Diagonal(x=1e4/total[ix]); cuts <- unique(quantile(m$umi,seq(0,1,.2))); bins <- findInterval(m$umi,cuts[-c(1,length(cuts))],left.open=TRUE)
   keep <- as.numeric((cs>0) %*% m$depth)>=10-1e-8
   z <- as.matrix(expr[keep,,drop=FALSE]); num <- vs <- numeric(nrow(z)); mass <- 0
   for(b in unique(bins)){
     sel <- which(bins==b); h <- m$zygosity[sel]=="Het"; nH <- sum(h); nC <- sum(!h); n <- length(h); k <- min(nH,nC)
     if(!k) next
     stopifnot(abs(sum(m$depth[sel][h])-k)<1e-6, abs(sum(m$depth[sel][!h])-k)<1e-6)
     r <- matrixStats::rowRanks(z[,sel,drop=FALSE],ties.method="average")
     u <- rowSums(r[,h,drop=FALSE])-nH*(nH+1)/2
     num <- num+k*(u/(nH*nC)-.5); vs <- vs+k*k*rowVars(r)/(n*nH*nC); mass <- mass+k
   }
   p <- rep(1,length(vs)); use <- vs>0;p[use] <- 2*pnorm(-abs(num[use]/sqrt(vs[use])))
   rna[[pop]] <- data.table(population=pop,gene=rownames(cs)[keep], RNA_rank_effect=num/mass,RNA_cell_FDR=p.adjust(p,"BH"))
  }
  rbindlist(rna)
}
