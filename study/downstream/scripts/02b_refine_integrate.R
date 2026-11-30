#!/usr/bin/env Rscript
# Rebuild the clean joint atlas under the FINAL locked QC (2026-06-21):
#   Run2 (A)  : emptyDrops<=0.10 + nUMI>=1000
#   prev1 (B) : emptyDrops<=0.10 + nUMI>=300
#   prev2 (C) : emptyDrops<=0.10 + nUMI>=300
# emptyDrops, doublet removal, and mito<=2% are already baked into 02_joint_clustered_relaxed.
# SCTransform v2 + Harmony are RE-FIT on the clean subset so variable genes / embedding are
# not influenced by the removed low-complexity nuclei. Markers use permissive thresholds.
# No label transfer; annotation will be marker + literature only.
suppressPackageStartupMessages({library(Seurat); library(harmony); library(dplyr); library(future); library(ggplot2)})
plan(sequential); options(future.globals.maxSize = 16 * 1024^3)
script_dir <- "study/downstream/scripts"
source(file.path(script_dir, "00_setup.R")); set.seed(42)
npcs_compute <- 50L; npcs_use <- 30L

obj <- readRDS(object_path("02_joint_clustered", "relaxed"))
floor_umi <- ifelse(obj$litter == "A_Run2", 1000, 300)
# Filter on the FULL-matrix nUMI (per-run total), not the integrated object's nCount_RNA
# (which is counted over the shared, mito-removed gene set and would drop ~boundary cells).
keep <- colnames(obj)[obj$nUMI >= floor_umi]
cat("FINAL-QC cells kept by litter:\n"); print(table(obj$litter[colnames(obj) %in% keep]))
obj <- subset(obj, cells = keep)
DefaultAssay(obj) <- "RNA"
obj <- DietSeurat(obj, assays = "RNA")   # drop old SCT / reductions / cluster cols; re-fit fresh

set.seed(42)
obj <- SCTransform(obj, assay = "RNA", vst.flavor = "v2", variable.features.n = 3000L, conserve.memory = TRUE, verbose = FALSE)
vf <- setdiff(VariableFeatures(obj), intersect(sex_linked_genes, rownames(obj)))
vf <- setdiff(vf, rownames(obj)[is_mito_feature(rownames(obj))])
VariableFeatures(obj) <- vf
set.seed(42); obj <- RunPCA(obj, assay = "SCT", npcs = npcs_compute, verbose = FALSE)
set.seed(42); obj <- RunHarmony(obj, group.by.vars = "litter", reduction.use = "pca", dims.use = seq_len(npcs_use), assay.use = "SCT", verbose = FALSE)
obj <- FindNeighbors(obj, reduction = "harmony", dims = seq_len(npcs_use), verbose = FALSE)
set.seed(42); obj <- FindClusters(obj, resolution = 0.3, random.seed = 42, verbose = FALSE)
obj$cluster <- as.character(Idents(obj))
set.seed(42); obj <- RunUMAP(obj, reduction = "harmony", dims = seq_len(npcs_use), seed.use = 42, verbose = FALSE)
cat("\nFINAL clean atlas:", ncol(obj), "cells,", length(unique(obj$cluster)), "clusters at res 0.3\n")

obj <- PrepSCTFindMarkers(obj, assay = "SCT", verbose = FALSE)
Idents(obj) <- "cluster"; set.seed(42)
mk <- FindAllMarkers(obj, assay = "SCT", only.pos = TRUE, min.pct = 0.05, logfc.threshold = 0.1, test.use = "wilcox", random.seed = 42, verbose = FALSE)
sig <- mk %>% filter(!is.na(p_val_adj), p_val_adj < 0.05) %>% arrange(cluster, desc(avg_log2FC))
safe_tsv(sig, file.path(OUT$tables, "02b_markers_all_significant.tsv.gz"))
safe_tsv(sig %>% group_by(cluster) %>% slice_head(n = 60) %>% ungroup(), file.path(OUT$tables, "02b_markers_top60.tsv"))

ng <- obj[[]] %>% group_by(cluster = as.character(seurat_clusters)) %>% summarise(med_nGene = median(nFeature_RNA), med_nUMI = median(nCount_RNA), .groups = "drop")
litcomp <- as.data.frame.matrix(table(obj$cluster, obj$litter))
litcomp$cluster <- rownames(litcomp)
ov <- as.data.frame(table(obj$cluster)); colnames(ov) <- c("cluster", "cells")
ov <- ov %>% mutate(cluster = as.character(cluster)) %>%
  left_join(ng, by = "cluster") %>%
  left_join(litcomp, by = "cluster") %>%
  left_join(sig %>% count(cluster, name = "n_sig"), by = "cluster") %>%
  left_join(sig %>% group_by(cluster) %>% summarise(top25 = paste(head(gene, 25), collapse = ", "), .groups = "drop"), by = "cluster") %>%
  arrange(as.integer(cluster))
safe_tsv(ov, file.path(OUT$tables, "02b_cluster_overview.tsv"))
cat("\n=== FINAL clusters (cells | med_nGene | litter A/B/C | n_sig | top markers) ===\n")
print(as.data.frame(ov %>% mutate(top25 = substr(top25, 1, 80))), row.names = FALSE)

saveRDS(obj, object_path("02b_clean_atlas", NULL), compress = TRUE)
p1 <- DimPlot(obj, group.by = "cluster", label = TRUE, repel = TRUE) + ggtitle("FINAL clean atlas, res 0.3") + theme(aspect.ratio = 1)
p2 <- DimPlot(obj, group.by = "litter") + ggtitle("FINAL atlas by litter") + theme(aspect.ratio = 1)
ggsave(file.path(OUT$figures, "02b_umap_cluster.png"), p1, width = 9, height = 8, dpi = 200, bg = "white")
ggsave(file.path(OUT$figures, "02b_umap_litter.png"), p2, width = 9, height = 8, dpi = 200, bg = "white")
cat("\ndone. object: 02b_clean_atlas.rds\n")
