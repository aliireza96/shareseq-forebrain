# Catalogue TF loci irrespective of pathway membership; test the exact same ChIP interval in each population.
suppressPackageStartupMessages({library(data.table);library(Seurat);library(Matrix);library(matrixStats);library(org.Mm.eg.db)})
script <- normalizePath(sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)))
preview <- dirname(dirname(script)); project <- dirname(dirname(preview)); tables <- file.path(preview,"tables")
out <- file.path(tables,"TF_promoters");dir.create(out,showWarnings=FALSE)
save_tsv <- function(x,f) fwrite(x,file.path(out,f),sep="\t",na="NA")
source(file.path(dirname(script),"female_pair_rna.R"))
source(file.path(dirname(script),"promoter_celltype_atac.R"))
primary <- fread(file.path(tables,"all_CTCF_peaks_annotated.tsv.gz"))[,reference:="Primary"]
extra <- fread(file.path(tables,"alternate_reference/all_CTCF_peaks_annotated.tsv.gz"))[,reference:="Additional"]
peaks <- rbindlist(list(primary,extra))[eligible & genomic_class=="Promoter" & !is.na(promoter_genes)]
stopifnot(!anyDuplicated(peaks$site))
genes <- peaks[,.(gene=trimws(unlist(strsplit(promoter_genes,",",fixed=TRUE)))),by=site]
cis <- unique(trimws(readLines(file.path(preview,"reference/cisTarget_allTFs_mm.txt"))))
symbols <- AnnotationDbi::keys(org.Mm.eg.db,keytype="SYMBOL")
old <- intersect(setdiff(cis,symbols),AnnotationDbi::keys(org.Mm.eg.db,keytype="ALIAS"))
aliases <- as.data.table(AnnotationDbi::select(org.Mm.eg.db,keys=old,columns="SYMBOL",keytype="ALIAS"))
alias_symbols <- aliases[,.(n=uniqueN(SYMBOL),symbol=SYMBOL[1L]),by=ALIAS][n==1L,symbol]
go_mf <- unique(na.omit(AnnotationDbi::select(org.Mm.eg.db,"GO:0003700","SYMBOL","GOALL")$SYMBOL))
genes[,cisTarget:=gene %chin% c(cis,alias_symbols)]
genes[,DNA_binding_TF_MF:=gene %chin% go_mf]
ens <- readLines(file.path(preview,"reference/Lambert_mouse_TFs_Ensembl.txt"))
mapped <- AnnotationDbi::select(org.Mm.eg.db,keys=unique(ens),columns="SYMBOL",keytype="ENSEMBL")
genes[,Lambert_mouse_ortholog:=gene %chin% na.omit(mapped$SYMBOL)]
sites <- merge(genes[Lambert_mouse_ortholog | DNA_binding_TF_MF],peaks,by="site")
sites[,shared_promoter:=grepl(",",promoter_genes,fixed=TRUE)]
sites <- sites[,.(reference,gene,site,feature,all_promoter_genes=promoter_genes,shared_promoter,Lambert_mouse_ortholog,DNA_binding_TF_MF,cisTarget,
                  direction,log2_ATAC,QC_log2,depth_support,quality_support,raw_cells_Control,raw_cells_Het,canonical_motif)]
rna <- female_pair_rna(project)
cells <- promoter_celltype_atac(sites,peaks,project,tables,cell_influence=TRUE)
cells <- merge(cells,rna,by=c("gene","population"),all.x=TRUE)
f3 <- fread(file.path(dirname(preview),"figure_3/data/Table_S3_gene_hits.tsv"))
f3 <- f3[,.(gene,population,Fig3_effect=Combined,Fig3_q=nucleus_gene_BH_Combined,Fig3_pairs_same_sign=pairs_same_sign)]
stopifnot(!anyDuplicated(f3,by=c("gene","population")))
cells <- merge(cells,f3,by=c("gene","population"),all.x=TRUE)
f5 <- fread(file.path(dirname(preview),"figure_4/v5/data/Table_S4_candidates.tsv"))
f5[,gene:=sites$gene[match(toupper(TF_gene),toupper(sites$gene))]]
f5 <- f5[!is.na(gene)][order(FDR,motif),.(motif_labels=paste(motif,collapse=" | "),motif_effects=paste(signif(effect_screen,4),collapse=" | "),
        motif_min_q=min(FDR),motif_direction=paste(sort(unique(ifelse(effect_screen<0,"lower","higher"))),collapse=" | ")),by=.(gene,population)]
cells <- merge(cells,f5,by=c("gene","population"),all.x=TRUE)
top_go <- fread(file.path(tables,"promoter_GO_top_terms.tsv"))
top_go <- top_go[,.(gene=trimws(unlist(strsplit(genes,",",fixed=TRUE)))),by=.(term,direction)]
top_go <- top_go[,.(top20_BP_terms=paste(unique(term),collapse=" | ")),by=.(gene,direction)]
sites <- merge(sites,top_go,by=c("gene","direction"),all.x=TRUE)
save_tsv(sites[order(gene,reference,site)],"peaks.tsv")
save_tsv(cells[order(gene,reference,site,population)],"by_cell_type.tsv.gz")
collapse <- function(x) paste(sort(unique(x)),collapse=" | ")
cells[, pooled_hit:=direction %chin% c("Lower in Het","Higher in Het")]
cells[, local_hit:=celltype_ATAC_candidate]
cells[, RNA_hit:=!is.na(RNA_cell_FDR) & RNA_cell_FDR<.05]
cells[, RNA_agrees:=RNA_hit & sign(RNA_rank_effect)==sign(celltype_ATAC_log2)]
cells[, sign_agrees:=sign(celltype_ATAC_log2)==sign(log2_ATAC)]
cells[, motif_hit:=!is.na(motif_min_q)]
summary <- cells[,.(measurable_peaks=uniqueN(site),lower_peaks=uniqueN(site[direction=="Lower in Het"]),
           higher_peaks=uniqueN(site[direction=="Higher in Het"]),primary_max_support=max(depth_support),
           celltype_ATAC=collapse(population[local_hit]),same_cell_ATAC_and_RNA=collapse(population[local_hit & RNA_hit]),
           same_direction_ATAC_and_RNA=collapse(population[local_hit & RNA_agrees]),
           same_cell_ATAC_and_motif=collapse(population[local_hit & motif_hit]),
           same_cell_ATAC_RNA_and_motif=collapse(population[local_hit & RNA_hit & motif_hit]),
           pooled_and_local_concordant_RNA=collapse(population[pooled_hit & local_hit & sign_agrees & RNA_agrees]),
           F3_listed=collapse(population[!is.na(Fig3_q)]),
           F5_motif_hits=collapse(population[motif_hit])),by=.(gene,reference)]
setnames(summary,"primary_max_support","max_pooled_depth_support")
save_tsv(summary[order(reference,gene)],"gene_index.tsv")
print(summary[,.(genes=.N,pooled_hits=sum(lower_peaks+higher_peaks>0),lower=sum(lower_peaks>0),higher=sum(higher_peaks>0),
                 pooled_and_local_directional_RNA=sum(nzchar(pooled_and_local_concordant_RNA)),
                 population_only=sum(lower_peaks+higher_peaks==0 & nzchar(celltype_ATAC))),by=reference])
