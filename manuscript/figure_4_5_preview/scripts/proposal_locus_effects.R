suppressPackageStartupMessages({library(data.table);library(Seurat);library(Matrix);library(matrixStats)})
script <- normalizePath(sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)))
p <- dirname(dirname(script)); tables <- file.path(p,"tables"); project <- dirname(dirname(p))
source(file.path(dirname(script),"promoter_celltype_atac.R"));source(file.path(dirname(script),"female_pair_rna.R"))
selection <- fread(text="site gene
M_chr16_42875204_42875504 Zbtb20
M_chr13_48260750_48261050 Id4
M_chr10_109010448_109010956 Syt1
M_chr6_99522867_99523167 Foxp1
M_chr13_99353076_99353376 Map1b
M_chr13_99515099_99515399 Map1b
Peak_43162 Nfix
Peak_20162 Spred1
Peak_26855 Spred1")
a <- rbindlist(list(fread(file.path(tables,"all_CTCF_peaks_annotated.tsv.gz")),fread(file.path(tables,"motif_regions/motif_region_results.tsv.gz"))),fill=TRUE)
rows <- merge(selection,a,by="site")[,.(site,gene,feature,promoter_genes,direction,log2_ATAC,QC_log2,depth_support,raw_cells_Control,raw_cells_Het)]
cells <- promoter_celltype_atac(rows,a,project,tables,cell_influence=TRUE)
rna <- female_pair_rna(project)
cells <- merge(cells,rna,by=c("gene","population"),all.x=TRUE)
fwrite(cells,file.path(tables,"proposal/locus_effects.tsv"),sep="\t",na="NA")
print(cells[gene %chin% c("Id4","Foxp1","Spred1") & (celltype_ATAC_candidate | population=="RG1"),.(gene,site,population,celltype_ATAC_log2,depth_PT_ATAC_log2,RNA_rank_effect,RNA_cell_FDR)])
