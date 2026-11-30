# A/B-only query refit adapted from trajectory analysis 19_rebuild_projection.R.
suppressPackageStartupMessages({
  library(Seurat); library(SeuratObject); library(slingshot); library(dplyr)
  library(tidyr); library(readr)
})
set.seed(42)

ROOT <- "study/downstream"
E18  <- "reference_atlases/E18p5_clean"
PKG  <- "study/intermediates/telencephalic_trajectory_branches"
source(file.path(ROOT, "scripts", "00_telencephalic_display_labels.R"))
this_file <- sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE))
figure_dir <- dirname(dirname(normalizePath(this_file)))
TAB <- file.path(figure_dir, "data")
atlas_ab <- read.delim(file.path(dirname(figure_dir), "figure_1/data/1C_atlas.tsv"))
stopifnot(nrow(atlas_ab)==8593L, setequal(atlas_ab$litter,c("A_Run2","B_prevRep1")))
REFDIR <- file.path(E18, "results/projection_09_rooted_v2/refs/objects")
msg <- function(...) cat(format(Sys.time(), "%H:%M:%S"), "|", ..., "\n")

SPECS <- list(
  dorsal = list(
    ref = file.path(REFDIR, "09a_dorsal_rg_ipc_exc_reference_lineage.rds"),
    stages = c("E13.5", "E14.5"), dims = 1:10, nfeat = 1200L,
    types = c("RG1", "Dorsal IPC", "Cortical ExN"),
    roots = c("RG1" = "dorsal_RGroot", "Dorsal IPC" = "dorsal_RGroot",
              "Cortical ExN" = "dorsal_RGroot"),
    reference_name = "Di Bella dorsal RG->IPC->ExN, E13.5-E14.5",
    root_desc = "dorsal radial glia"),
  LGE = list(
    ref = file.path(REFDIR, "09a_ventral_lge_spn_reference_lineage.rds"),
    stages = NULL, dims = 1:20, nfeat = 1500L,
    types = c("RG2", "Ventral IPC", "SPN"),
    roots = c("RG2" = "LGE_apicalroot", "Ventral IPC" = "LGE_apicalroot",
              "SPN" = "LGE_cyclingroot"),
    reference_name = "Mayer LGE",
    root_desc = "LGE apical RG (RG2, Ventral IPC); LGE cycling progenitor (SPN)"),
  MGE = list(
    ref = file.path(REFDIR, "09a_ventral_mge_in_reference_lineage.rds"),
    stages = NULL, dims = 1:20, nfeat = 1500L,
    types = c("MGE-CIN (Lhx6+)"),
    roots = c("MGE-CIN (Lhx6+)" = "MGE_cyclingroot"),
    reference_name = "Mayer MGE->interneuron",
    root_desc = "MGE cycling progenitor"))

EXCLUDED <- c("Cajal-Retzius" = "hem-derived; orders after Cortical ExN; no CR state in reference",
              "MGE-pallidal (Lhx8+)" = "no pallidal state in any available reference")

msg("loading atlas")
a <- readRDS(file.path(ROOT, "results", "objects", "03_final_annotated.rds"))
a <- subset(a, cells=atlas_ab$barcode)
stopifnot(setequal(colnames(a),atlas_ab$barcode))
md <- a[[]]; lab <- relabel_telencephalic_exact(as.character(md$umap_label))
umap_all <- data.frame(cell=atlas_ab$barcode,UMAP_1=atlas_ab$umap1,UMAP_2=atlas_ab$umap2)

prep <- function(x, features, npcs) {
  DefaultAssay(x) <- "RNA"
  if ("JoinLayers" %in% getNamespaceExports("SeuratObject"))
    x <- tryCatch(SeuratObject::JoinLayers(x, assay = "RNA"), error = function(e) x)
  x <- NormalizeData(x, assay = "RNA", verbose = FALSE)
  x <- FindVariableFeatures(x, assay = "RNA", nfeatures = 2500, verbose = FALSE)
  features <- intersect(features, rownames(x))
  x <- ScaleData(x, assay = "RNA", features = features, verbose = FALSE)
  RunPCA(x, assay = "RNA", features = features, npcs = npcs,
         reduction.name = "rna_pca", verbose = FALSE)
}

lge_apical_pt <- function(ref) {
  cl <- as.character(ref$seurat_clusters)
  ap <- names(which(tapply(ref$LGE_root_role == "sensitivity_root", cl, mean) > 0.5))
  sl <- slingshot::slingshot(Embeddings(ref, "pca")[, 1:20], clusterLabels = cl, start.clus = ap)
  setNames(rowMeans(slingshot::slingPseudotime(sl), na.rm = TRUE), colnames(ref))
}

out <- list(); qc <- list()
for (ln in names(SPECS)) {
  sp <- SPECS[[ln]]
  msg("lineage: ", ln, "  query = ", paste(sp$types, collapse = ", "))
  k <- md$include_primary %in% TRUE & lab %in% sp$types
  qry <- subset(a, cells = colnames(a)[k])
  qry$telen <- lab[k]

  ref <- readRDS(sp$ref)
  if (!is.null(sp$stages))
    ref <- subset(ref, cells = colnames(ref)[as.character(ref$stage) %in% sp$stages])
  msg("  reference cells: ", ncol(ref))

  pts <- list()
  if (ln == "dorsal") pts$dorsal_RGroot <- setNames(ref$pseudotime_ref, colnames(ref))
  if (ln == "LGE") {
    pts$LGE_cyclingroot <- setNames(ref$pseudotime_ref, colnames(ref))
    pts$LGE_apicalroot  <- lge_apical_pt(ref)
  }
  if (ln == "MGE") pts$MGE_cyclingroot <- setNames(ref$pseudotime_ref, colnames(ref))

  DefaultAssay(ref) <- "RNA"; DefaultAssay(qry) <- "RNA"
  ref <- FindVariableFeatures(NormalizeData(ref, verbose = FALSE), nfeatures = 2500, verbose = FALSE)
  qry <- FindVariableFeatures(NormalizeData(qry, verbose = FALSE), nfeatures = 2500, verbose = FALSE)
  feats <- head(intersect(unique(c(VariableFeatures(ref), VariableFeatures(qry))),
                          intersect(rownames(ref), rownames(qry))), sp$nfeat)
  r2 <- prep(ref, feats, max(sp$dims)); q2 <- prep(qry, feats, max(sp$dims))
  anc <- FindTransferAnchors(reference = r2, query = q2, normalization.method = "LogNormalize",
                             reference.assay = "RNA", query.assay = "RNA", reduction = "pcaproject",
                             reference.reduction = "rna_pca", dims = sp$dims, features = feats,
                             verbose = FALSE)
  na <- nrow(slot(anc, "anchors")); msg("  anchors: ", na)

  tr <- vapply(names(pts), function(nm) {
    v <- pts[[nm]][colnames(r2)]; v[!is.finite(v)] <- mean(v[is.finite(v)])
    rd <- matrix(v, nrow = 1, dimnames = list("pt", colnames(r2)))
    pr <- TransferData(anchorset = anc, refdata = rd, dims = sp$dims,
                       k.weight = min(30L, ncol(r2) - 1L), verbose = FALSE)
    m <- if (inherits(pr, "Assay")) GetAssayData(pr, layer = "data") else as.matrix(pr)
    as.numeric(m[1, colnames(q2)])
  }, numeric(ncol(q2)))
  if (is.null(dim(tr))) tr <- matrix(tr, ncol = length(pts), dimnames = list(NULL, names(pts)))
  colnames(tr) <- names(pts)

  tl <- as.character(q2$telen)
  root_for <- sp$roots[tl]
  d <- tibble(cell = colnames(q2), telen_label = tl, lineage = ln,
              reference = sp$reference_name, root_desc = sp$root_desc,
              root_used = unname(root_for),
              pseudotime = tr[cbind(seq_along(tl), match(root_for, colnames(tr)))])
  mq <- md[colnames(q2), ]
  d$sex <- as.character(mq$sex); d$zygosity <- as.character(mq$zygosity)
  d$litter <- as.character(mq$litter); d$sample_unit <- as.character(mq$sample_unit)
  out[[ln]] <- d
  qc[[ln]] <- tibble(lineage = ln, reference = sp$reference_name, ref_cells = ncol(r2),
                     query_cells = ncol(q2), anchors = na,
                     dims = max(sp$dims), features = length(feats),
                     query_set = paste(sp$types, collapse = " + "))
  rm(ref, qry, r2, q2, anc); invisible(gc())
}
rm(a); invisible(gc())

cells <- bind_rows(out) %>% left_join(umap_all, by = "cell")

# ---------------------------------------------------- ADJUSTED (litter-centred)
base <- cells %>% filter(zygosity == "Control") %>%
  group_by(telen_label, litter) %>%
  summarise(ctrl_med = median(pseudotime, na.rm = TRUE), .groups = "drop")
cells <- cells %>% left_join(base, by = c("telen_label", "litter")) %>%
  mutate(pt_raw = pseudotime, pt_adj = pt_raw - ctrl_med)

stopifnot(nrow(cells)==7831L, all(is.finite(cells$pt_raw)), !anyDuplicated(cells$cell))
write_tsv(cells, file.path(TAB, "AB_projection.tsv.gz"))
write_tsv(bind_rows(qc), file.path(TAB, "AB_projection_QC.tsv"))
write_tsv(tibble(excluded = names(EXCLUDED), reason = unname(EXCLUDED)),
          file.path(TAB, "AB_excluded_populations.tsv"))

