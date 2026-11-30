# Rscript scripts/prepare.R
suppressPackageStartupMessages({library(data.table);library(Matrix);library(matrixStats);library(Seurat)})
out <- dirname(dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(),value=TRUE)))))
man <- dirname(out); project <- dirname(man)
disc <- file.path(man,"figure_5/ctcf_peak_locations/broader_screen/discovery")
put <- function(x,n) fwrite(x,file.path(out,"tables",n),sep="\t",na="NA")
a <- fread(file.path(dirname(disc),"depth_balanced_site_effects.tsv.gz"))[litter=="A" & sex=="Female"]
a <- merge(a,fread(file.path(disc,"QC_sensitivity.tsv.gz")),by=c("feature","population"),all.x=TRUE)
a[,log2_ATAC:=log2((het_normalized+2)/(control_normalized+2))]
a[,passes:=pooled_cells>=5-1e-8 & abs(log2_ATAC)>=.5 & !is.na(QC_support) & QC_support>=3-1e-8 & sign(QC_log2)==sign(log2_ATAC)]
a[,priority:=pmin(abs(log2_ATAC),abs(QC_log2))]
links <- fread(file.path(disc,"peak_gene_links.tsv.gz"))
by_site <- links[,.(promoters=paste(sort(unique(gene[promoter])),collapse=", "),contacts=paste(sort(unique(gene[!is.na(contact_kb)])),collapse=", ")),by=feature]
ranked <- merge(a[passes==TRUE],by_site,by="feature",all.x=TRUE)
setorder(ranked,-priority,-pooled_cells)
put(ranked,"female_ATAC_candidates.tsv")
# RNA expression filter, normalization, ranks and BH correction are all specific to this pair.
source(file.path(out,"scripts/female_pair_rna.R"))
rna <- female_pair_rna(project)
j <- merge(merge(ranked,links,by="feature",allow.cartesian=TRUE),rna,by=c("population","gene"),all.x=TRUE)
setorder(j,-priority,-pooled_cells)
put(j,"female_candidate_gene_evidence.tsv.gz")
regions <- fread(file.path(disc,"regional_contrasts.tsv"))[pair=="A_F" & scope=="all eligible populations"]
put(regions,"female_regional_contrasts.tsv")
foc <- fread(text="region|feature|gene
Spred1 promoter|chr2-117120182-117121325|Spred1
Spred1 contact|chr2-116975303-116976228|Spred1
Zbtb20 promoter|chr16-42875004-42876010|Zbtb20
Mbd3 promoter|chr10-80398694-80399343|Mbd3
Nol4 promoter|chr18-23041271-23042003|Nol4
Zmiz1 contact|chr14-25317740-25318603|Zmiz1",sep="|")
focus <- merge(merge(foc,a,by="feature"),rna,by=c("population","gene"),all.x=TRUE)
put(focus,"CTCF_display.tsv")
print(focus[population %in% c("RG1","MGE-CIN (Lhx6+)") & passes,.(region,population,log2_ATAC,RNA_rank_effect,RNA_cell_FDR)])
print(ranked[,.(unique_sites=uniqueN(feature),site_population_rows=.N),by=evidence])
