#!/usr/bin/env Rscript
# Finalize the clean atlas at the chosen resolution 0.5 (17 clusters) and compute
# the definitive marker table. Output is the input to stage 03 (annotation).
suppressPackageStartupMessages({library(Seurat); library(dplyr); library(future); library(ggplot2)})
plan(sequential); options(future.globals.maxSize = 16 * 1024^3)
script_dir <- "study/downstream/scripts"
source(file.path(script_dir, "00_setup.R")); set.seed(42)

obj <- readRDS(object_path("02b_atlas_multires", NULL))
DefaultAssay(obj) <- "SCT"
res_col <- grep("res\\.0\\.5$", colnames(obj[[]]), value = TRUE)[1]
obj$cluster <- as.character(obj[[]][[res_col]])
obj$seurat_clusters <- factor(obj$cluster, levels = sort(unique(as.integer(obj$cluster))))
Idents(obj) <- "cluster"
cat("finalized at resolution 0.5:", length(unique(obj$cluster)), "clusters\n")

set.seed(42); obj <- PrepSCTFindMarkers(obj, assay = "SCT", verbose = FALSE)
set.seed(42)
mk <- FindAllMarkers(obj, assay = "SCT", only.pos = TRUE, min.pct = 0.05, logfc.threshold = 0.1, test.use = "wilcox", random.seed = 42, verbose = FALSE)
sig <- mk %>% filter(!is.na(p_val_adj), p_val_adj < 0.05) %>% arrange(cluster, desc(avg_log2FC))
safe_tsv(sig, file.path(OUT$tables, "02c_markers_all_significant.tsv.gz"))
safe_tsv(sig %>% group_by(cluster) %>% slice_head(n = 60) %>% ungroup(), file.path(OUT$tables, "02c_markers_top60.tsv"))

ng <- obj[[]] %>% group_by(cluster = as.character(seurat_clusters)) %>% summarise(med_nGene = median(nFeature_RNA), med_nUMI = median(nCount_RNA), .groups = "drop")
lit <- as.data.frame.matrix(table(obj$cluster, obj$litter)); lit$cluster <- rownames(lit)
ov <- as.data.frame(table(obj$cluster)); colnames(ov) <- c("cluster", "cells")
ov <- ov %>% mutate(cluster = as.character(cluster)) %>% left_join(ng, by = "cluster") %>% left_join(lit, by = "cluster") %>%
  left_join(sig %>% count(cluster, name = "n_sig"), by = "cluster") %>%
  left_join(sig %>% group_by(cluster) %>% summarise(top25 = paste(head(gene, 25), collapse = ", "), .groups = "drop"), by = "cluster") %>%
  arrange(as.integer(cluster))
safe_tsv(ov, file.path(OUT$tables, "02c_cluster_overview.tsv"))
cat("\n=== FINAL res-0.5 clusters (cells | med_nGene | A/B/C | n_sig | top markers) ===\n")
print(as.data.frame(ov %>% mutate(top25 = substr(top25, 1, 78))), row.names = FALSE)

saveRDS(obj, object_path("02c_clean_atlas", NULL), compress = TRUE)
p1 <- DimPlot(obj, group.by = "cluster", label = TRUE, repel = TRUE) + ggtitle("FINAL atlas res 0.5 (17 clusters)") + theme(aspect.ratio = 1)
p2 <- DimPlot(obj, group.by = "litter") + ggtitle("FINAL atlas by litter") + theme(aspect.ratio = 1)
ggsave(file.path(OUT$figures, "02c_umap_cluster.png"), p1, width = 9, height = 8, dpi = 200, bg = "white")
ggsave(file.path(OUT$figures, "02c_umap_litter.png"), p2, width = 9, height = 8, dpi = 200, bg = "white")
cat("\ndone. object: 02c_clean_atlas.rds (res 0.5)\n")
