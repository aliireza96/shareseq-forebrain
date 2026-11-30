# Resolve the coverage bias and compare selected promoter loci with RNA in the same embryo pair.
suppressPackageStartupMessages({library(data.table);library(Matrix);library(matrixStats);library(Seurat)})
script <- normalizePath(sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)))
preview <- dirname(dirname(script)); project <- dirname(dirname(preview)); tables <- file.path(preview,"tables")
read <- function(n) fread(file.path(tables,n))
save_table <- function(x,n) fwrite(x,file.path(tables,n),sep="\t",na="NA")
all_sites <- read("all_CTCF_peaks_annotated.tsv.gz")
coverage <- rbindlist(lapply(c(0,3,5,10),function(n){
  sites <- if(n==0) all_sites else all_sites[female_chromosome & depth_support>=n-1e-8 & quality_support>=ceiling(0.6*n)-1e-8]
  sites[,.(minimum_depth_support=n,minimum_qc_support=ceiling(0.6*n),peaks=.N,promoters=sum(genomic_class=="Promoter"),
           pct_promoter=100*mean(genomic_class=="Promoter"))]
}))
save_table(coverage,"promoter_fraction_by_coverage.tsv")
gos <- read("promoter_GO_top_terms.tsv")
genes <- read("promoter_GO_gene_universe.tsv.gz")
source(file.path(dirname(script),"female_pair_rna.R"))
rna <- female_pair_rna(project)
previous <- unique(read("female_candidate_gene_evidence.tsv.gz")[!is.na(RNA_cell_FDR),.(gene,population,RNA_rank_effect,RNA_cell_FDR)])
compare <- rna[previous,on=.(gene,population)]
stopifnot(max(abs(compare$RNA_rank_effect-compare$i.RNA_rank_effect))<1e-9,
          max(abs(compare$RNA_cell_FDR-compare$i.RNA_cell_FDR))<1e-9)
membership <- gos[,.(gene=trimws(unlist(strsplit(genes,",",fixed=TRUE)))),by=.(direction,GO,term,fold,p,FDR)]
members <- membership[,.(terms=paste(term,collapse=" | ")),by=.(gene,direction)]
index <- merge(genes,members,by=c("direction","gene"))
index <- all_sites[,.(site,promoter_genes,canonical_motif,raw_cells_Control,raw_cells_Het)][index,on="site"]
rna_summary <- rna[,.(RNA_populations_tested=.N,
  same_pair_RNA_lower_FDR_0.05=paste(population[RNA_rank_effect<0 & RNA_cell_FDR<.05],collapse=" | "),
  same_pair_RNA_higher_FDR_0.05=paste(population[RNA_rank_effect>0 & RNA_cell_FDR<.05],collapse=" | ")),by=gene]
save_table(merge(index,rna_summary,by="gene",all.x=TRUE)[order(direction,gene,site)],"promoter_GO_followup_index.tsv")
selected <- c("Zbtb20","Map1b","Mapt","Pten","Ext1","Dnm3","Hap1","Bicdl1")
sites <- genes[gene %chin% selected]
source(file.path(dirname(script),"promoter_celltype_atac.R"))
cells <- promoter_celltype_atac(sites,all_sites,project,tables)
cells <- merge(cells,rna,by=c("gene","population"),all.x=TRUE)
save_table(cells[order(gene,site,population)],"promoter_loci_same_pair_ATAC_RNA.tsv")
