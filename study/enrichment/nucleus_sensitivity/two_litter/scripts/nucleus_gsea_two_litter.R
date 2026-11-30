# Four embryo pairs (litters A and B x both sexes): depth-stratified nucleus-level Wilcoxon
# ranks and GO GSEA. Copied from ../../scripts/nucleus_gsea.R (litter A only); changes:
#  1. nuclei from A_Run2 and B_prevRep1 (8,593 in the nine populations), each litter's own
#     stage-01 SoupX counts; each nucleus is normalized by its own full-matrix UMI total;
#     the gene universe is the genes present in both litters' matrices.
#  2. expression filter on depth-weighted pseudobulk of the 8 litter x sex x genotype units,
#     design ~ litter + sex + zygosity.
#  3. strata = litter x sex; UMI quintiles inside each stratum (as the stored depth weights).
#     Het and Control are compared only within a litter; nothing is compared across litters.
#  4. arms: Combined (all four pairs, summed numerators, variances and matched mass, as the
#     original combined the sexes), Female and Male (both litters), A_Run2 and B_prevRep1
#     (both sexes), and gene results for each single pair (no GSEA for single pairs).
suppressPackageStartupMessages({
 library(data.table);library(Seurat);library(edgeR);library(matrixStats);library(fgsea)
 library(org.Mm.eg.db);library(AnnotationDbi)
})
arg <- sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE))
root <- dirname(dirname(normalizePath(arg))); ns <- dirname(root); atlas <- dirname(ns)
project <- normalizePath(".")
out <- file.path(root,"data"); dir.create(out,showWarnings=FALSE,recursive=TRUE)
objs <- file.path(project,"study/downstream/results/objects")
m <- fread(file.path(atlas,"data/atlas_weights.tsv.gz"))[litter %in% c("A_Run2","B_prevRep1")]
stopifnot(nrow(m)==8593,!anyDuplicated(m$barcode),uniqueN(m$umap_label)==9)
load_counts <- function(file, bc){ o <- readRDS(file.path(objs,file)); LayerData(o,assay="RNA",layer="counts")[,bc,drop=FALSE] }
xa <- load_counts("01_run2_raw_relaxed.rds", m[litter=="A_Run2",barcode])
xb <- load_counts("01_prev1_raw_relaxed.rds", m[litter=="B_prevRep1",barcode])
total <- c(Matrix::colSums(xa), Matrix::colSums(xb))
shared <- intersect(rownames(xa), rownames(xb))
x <- cbind(xa[shared,], xb[shared,])[,m$barcode]; total <- total[m$barcode]
stopifnot(all(total>0)); rm(xa,xb); gc(verbose=FALSE)
bp <- as.data.table(AnnotationDbi::select(org.Mm.eg.db,keys=keys(org.Mm.eg.db,keytype="GOALL"),
  columns=c("SYMBOL","ONTOLOGYALL"),keytype="GOALL"))
bp <- unique(bp[ONTOLOGYALL=="BP" & !is.na(SYMBOL),.(GOALL,SYMBOL)])
sets <- split(bp$SYMBOL,bp$GOALL);sets <- sets[lengths(sets)>=15 & lengths(sets)<=500]
paths <- list(); genes <- list(); bins <- list()
set.seed(143)
for(pop in sort(unique(m$umap_label))){
    ix <- which(m$umap_label==pop); meta <- copy(m[ix]); counts <- x[,ix,drop=FALSE]
    units <- unique(meta[,.(litter,sex,zygosity)])[order(litter,sex,zygosity)]
    groups <- match(with(meta,paste(litter,sex,zygosity)),with(units,paste(litter,sex,zygosity)))
    membership <- Matrix::sparseMatrix(i=seq_len(nrow(meta)),j=groups,x=meta$depth,dims=c(nrow(meta),nrow(units)))
    sums <- as.matrix(counts %*% membership)
    keep <- filterByExpr(DGEList(sums),design=model.matrix(~litter+sex+zygosity,units))
    expr <- counts[keep,,drop=FALSE] %*% Matrix::Diagonal(x=1e4/total[ix])
    symbol <- rownames(counts)[keep]
    strata <- list()
    for(l in c("A_Run2","B_prevRep1")) for(s in c("Female","Male")){
        ids <- which(meta$litter==l & meta$sex==s)
        br <- unique(as.numeric(quantile(meta$umi[ids],seq(0,1,length.out=6))))
        band <- findInterval(meta$umi[ids],br[-c(1,length(br))],left.open=TRUE)
        num <- varsum <- numeric(length(symbol)); mass <- 0
        for(b in sort(unique(band))){
            j <- ids[band==b]; h <- meta$zygosity[j]=="Het"; nh <- sum(h);nc <- sum(!h); n <- length(h)
            k <- min(nh,nc)
            stopifnot(abs(sum(meta$depth[j][h])-k)<1e-7,abs(sum(meta$depth[j][!h])-k)<1e-7)
            bins[[length(bins)+1L]] <- data.table(population=pop,litter=l,sex=s,bin=b,n_het=nh,n_control=nc,matched_mass=k)
            if(!k)next
            r <- matrixStats::rowRanks(as.matrix(expr[,j,drop=FALSE]),ties.method="average")
            u <- rowSums(r[,h,drop=FALSE])-nh*(nh+1)/2
            num <- num+k*(u/(nh*nc)-0.5)
            varsum <- varsum+k^2*matrixStats::rowVars(r)/(n*nh*nc)
            mass <- mass+k
        }
        strata[[paste(l,s,sep="|")]] <- list(num=num,variance=varsum,mass=mass)
    }
    add <- function(keys) Reduce(function(a,b) Map(`+`,a,b), strata[keys])
    arms <- list(Combined=add(names(strata)),
                 Female=add(c("A_Run2|Female","B_prevRep1|Female")), Male=add(c("A_Run2|Male","B_prevRep1|Male")),
                 A_Run2=add(c("A_Run2|Female","A_Run2|Male")), B_prevRep1=add(c("B_prevRep1|Female","B_prevRep1|Male")))
    for(arm in c(names(arms),names(strata))){
        stats <- if(arm %in% names(arms)) arms[[arm]] else strata[[arm]]
        if(stats$mass==0) next
        z <- numeric(length(symbol));informative <- stats$variance>0
        z[informative] <- stats$num[informative]/sqrt(stats$variance[informative])
        names(z) <- symbol
        stopifnot(all(is.finite(z)))
        gene_p <- 2*pnorm(-abs(z))
        genes[[length(genes)+1L]] <- data.table(population=pop,arm=arm,gene=symbol,
             auc_minus_half=stats$num/stats$mass,z=z,p=gene_p,nucleus_gene_BH=p.adjust(gene_p,"BH"),matched_mass=stats$mass)
        if(!(arm %in% names(arms))) next
        res <- as.data.table(fgseaSimple(sets,sort(z,decreasing=TRUE),minSize=15,maxSize=500,nperm=4000,nproc=1))
        res[,leadingEdge:=vapply(leadingEdge,paste,collapse="/",FUN.VALUE=character(1))]
        res[, `:=`(population=pop,arm=arm,matched_mass=stats$mass)]
        paths[[length(paths)+1L]] <- res
    }
    message("Completed ",pop)
}
fwrite(rbindlist(paths),file.path(out,"nucleus_GO.tsv.gz"),sep="\t")
fwrite(rbindlist(genes),file.path(out,"nucleus_gene_ranks.tsv.gz"),sep="\t")
fwrite(rbindlist(bins),file.path(out,"matching_bins.tsv"),sep="\t")
writeLines(capture.output(sessionInfo()),file.path(out,"sessionInfo.txt"))
