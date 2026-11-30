#!/usr/bin/env Rscript

# Normalization: SCT v2 for structure, visualization, markers, and modules.
# Count-scale matrices are reserved for pseudobulk and ambient correction.

set.seed(42)
options(stringsAsFactors = FALSE)
options(future.globals.maxSize = as.numeric(Sys.getenv("RELAXED_FUTURE_GB", "24")) * 1024^3)
if (exists("mem.maxVSize")) try(mem.maxVSize(Inf), silent = TRUE)

suppressPackageStartupMessages({
  library(Matrix)
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(readr)
  library(ggplot2)
  library(scales)
})

`%||%` <- function(x, y) if (is.null(x) || !length(x)) y else x

script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1]
SCRIPT_DIR <- if (length(script_arg) && !is.na(script_arg)) {
  dirname(normalizePath(sub("^--file=", "", script_arg), mustWork = TRUE))
} else {
  "study/downstream/scripts"
}
ROOT <- normalizePath(dirname(SCRIPT_DIR), mustWork = FALSE)
smoke_mode <- identical(Sys.getenv("RELAXED_SMOKE", "0"), "1")
ANALYSIS_ROOT <- if (smoke_mode) file.path(ROOT, "smoke") else ROOT
PROJECT_ROOT <- "."
PREPROC_ROOT <- file.path(PROJECT_ROOT, "preprocessing/results")   # was results_full
REF_INPUTS <- file.path(ROOT, "reference_inputs")                     # annotation/QC inputs extracted from the retired run2 / run2_plus_prevrep1 dirs
SHARE_ROOT <- normalizePath(".", mustWork = TRUE)
E18_ROOT <- file.path(SHARE_ROOT, "reference_atlases", "E18p5_clean")

INPUT <- list(
  run2_matrix = file.path(PREPROC_ROOT, "rna", "RNA", "matrix"),
  run2_fdr = file.path(REF_INPUTS, "emptyDrops_fdr.rds"),
  run2_atac_nfrag = file.path(PREPROC_ROOT, "atac", "ATAC", "qc", "ATAC_bc_nfrags.tsv"),
  run2_fragments = file.path(PREPROC_ROOT, "atac", "ATAC", "fragments", "ATAC.fragments.bed.gz"),
  prev1_counts = file.path(SHARE_ROOT, "clean_fastq_files", "preprocesed_20260322_q10", "RNA_1.counts.tsv"),
  prev1_fdr_cache = file.path(REF_INPUTS, "check_prev1_emptydrops_per_barcode.rds"),
  prev2_counts = file.path(SHARE_ROOT, "clean_fastq_files", "preprocesed_20260322_q10", "RNA_2.counts.tsv"),
  prev1_fragments_forbidden = file.path(SHARE_ROOT, "clean_fastq_files", "ATAC_fragments", "ATAC_1.fragments.bed.gz"),
  bulk_stringtie = file.path(SHARE_ROOT, "CTCF_bulk_e14.5", "ctcf_bulk_rna_counts_e14.5"),
  bulk_historical_transcripts = file.path(SHARE_ROOT, "CTCF_bulk_e14.5", "ctcf_filtered_aggregated_transcripts.xlsx"),
  strict_annotation = file.path(REF_INPUTS, "03b_joint_annotated_primary.rds"),
  strict_annotation_table = file.path(REF_INPUTS, "03_primary_joint_annotation_curated.tsv"),
  gaba_annotation = file.path(REF_INPUTS, "11b_gaba_subset_reclustered_curated.rds")
)

OUT <- list(
  objects = file.path(ANALYSIS_ROOT, "results", "objects"),
  tables = file.path(ANALYSIS_ROOT, "results", "tables"),
  figures = file.path(ANALYSIS_ROOT, "results", "figures"),
  logs = file.path(ANALYSIS_ROOT, "results", "logs"),
  reports = file.path(ANALYSIS_ROOT, "results", "reports"),
  session = file.path(ANALYSIS_ROOT, "results", "session_info"),
  tmp = file.path(ANALYSIS_ROOT, "results", "tmp"),
  atac = file.path(ANALYSIS_ROOT, "results", "atac")
)
invisible(lapply(c(list(ROOT, ANALYSIS_ROOT, SCRIPT_DIR), OUT), dir.create, recursive = TRUE, showWarnings = FALSE))

RESULTS_LOG <- file.path(ANALYSIS_ROOT, "RESULTS_LOG.md")
FIGURE_INDEX <- file.path(ANALYSIS_ROOT, "FIGURE_INDEX.tsv")

msg <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")), ..., "\n", sep = "")
stop_missing <- function(paths) {
  missing <- paths[!file.exists(paths)]
  if (length(missing)) stop("Missing required input(s):\n", paste(missing, collapse = "\n"), call. = FALSE)
}

assert_no_rep2 <- function(x, where = "data", allow = FALSE) {
  vals <- unique(as.character(unlist(x, use.names = FALSE)))
  bad <- vals[grepl("P1[.]04|RNA_2|Replicate 2|prevRep2", vals, ignore.case = TRUE)]
  if (length(bad) && !allow) stop("Unplanned Replicate 2 detected in ", where, ": ", paste(head(bad), collapse = ", "), call. = FALSE)
  invisible(TRUE)
}

assert_run2_only_atac <- function(metadata, where = "ATAC") {
  assert_no_rep2(metadata, where)
  run_vals <- unique(tolower(as.character(metadata$run %||% "run2")))
  if (any(!run_vals %in% c("run2"))) stop("Non-Run2 cells detected in ", where, call. = FALSE)
  invisible(TRUE)
}

strip_ensembl_version <- function(x) sub("[.].*$", "", x)
normalize_run2_barcode <- function(x) gsub(",", "+", x, fixed = TRUE)
normalize_prev_barcode <- function(x) gsub(",", "+", sub(",P1[.]02$", "", x), fixed = TRUE)
extract_r1 <- function(x) sub("^((R1[.]\\d+)).*$", "\\1", x)

assign_sample_from_r1 <- function(r1) {
  n <- suppressWarnings(as.integer(sub("^R1[.]", "", r1)))
  pos <- (n - 1L) %% 12L
  out <- ifelse(pos < 3, "Male_Control", ifelse(pos < 6, "Male_Het", ifelse(pos < 9, "Female_Control", "Female_Het")))
  out[is.na(n)] <- NA_character_
  factor(out, levels = c("Male_Control", "Male_Het", "Female_Control", "Female_Het"))
}

sample_to_sex <- function(x) factor(ifelse(grepl("^Male", x), "Male", "Female"), levels = c("Male", "Female"))
sample_to_zygosity <- function(x) factor(ifelse(grepl("Control$", x), "Control", "Het"), levels = c("Control", "Het"))
make_sample_unit <- function(litter, sex, zygosity) paste(litter, sex, zygosity, sep = "|")

qc_tier_table <- tibble::tribble(
  ~run, ~tier, ~min_gene, ~min_umi, ~umi_strict_gt, ~max_gene, ~max_umi, ~max_mito, ~max_fdr,
  "run2", "relaxed", 100L, 0L, FALSE, 10000L, Inf, 2, 0.10,
  "run2", "middle", 100L, 0L, FALSE, 10000L, Inf, 2, 0.05,
  "run2", "strict", 500L, 1000L, FALSE, 10000L, Inf, 2, 0.01,
  "prev1", "relaxed", 100L, 0L, FALSE, 10000L, Inf, 2, 0.10,
  "prev1", "middle", 100L, 0L, FALSE, 10000L, Inf, 2, 0.05,
  "prev1", "strict", 500L, 1000L, FALSE, 10000L, Inf, 2, 0.01,
  "prev2", "relaxed", 100L, 0L, FALSE, 10000L, Inf, 2, 0.10,
  "prev2", "middle", 100L, 0L, FALSE, 10000L, Inf, 2, 0.05,
  "prev2", "strict", 500L, 1000L, FALSE, 10000L, Inf, 2, 0.01
)

pass_qc_tier <- function(meta, run_name, tier_name) {
  q <- qc_tier_table %>% dplyr::filter(.data$run == run_name, .data$tier == tier_name)
  if (nrow(q) != 1L) stop("Unknown QC tier: ", run_name, "/", tier_name)
  umi_ok <- if (q$umi_strict_gt) meta$nUMI > q$min_umi else meta$nUMI >= q$min_umi
  fdr_ok <- if (is.finite(q$max_fdr)) !is.na(meta$emptyDrops_FDR) & meta$emptyDrops_FDR <= q$max_fdr else TRUE
  meta$nGene >= q$min_gene & meta$nGene <= q$max_gene & umi_ok &
    meta$nUMI <= q$max_umi & meta$pct_mito <= q$max_mito & fdr_ok
}

contrast_registry <- tibble::tribble(
  ~contrast, ~subset_sex, ~design, ~coefficient, ~inference,
  "Male_Het_vs_Control", "Male", "~ litter + zygosity", "zygosityHet", "replicate-aware RNA; exploratory ATAC",
  "Female_Het_vs_Control", "Female", "~ litter + zygosity", "zygosityHet", "replicate-aware RNA; exploratory ATAC",
  "All_Het_vs_Control", "All", "~ litter + sex + zygosity", "zygosityHet", "replicate-aware RNA; exploratory ATAC",
  "Sex_by_genotype", "All", "~ litter + sex * zygosity", "sexFemale:zygosityHet", "replicate-aware RNA; descriptive ATAC interaction"
)

is_mito_feature <- function(x) grepl("^mt-", x, ignore.case = TRUE)
sex_linked_genes <- c("Xist", "Tsix", "Ddx3y", "Uty", "Eif2s3y", "Kdm5d", "Usp9y", "Zfy1", "Zfy2", "Rps4y1", "Sry")
ambient_genes <- c("Hba-a1", "Hba-a2", "Hbb-bs", "Hbb-bt", "Hbb-y", "Hbb-bh1", "Hbb-bh2")
stress_genes <- c("Fos", "Fosb", "Jun", "Junb", "Jund", "Atf3", "Egr1", "Egr2", "Ddit3")

marker_sets <- list(
  "RG1" = c("Pax6", "Emx1", "Sox2", "Fabp7", "Hes5", "Slc1a3"),
  "Cycling prog" = c("Mki67", "Top2a", "Pcna", "Cdk1", "Cenpf"),
  "IPC-newborn ExN" = c("Eomes", "Neurog2", "Neurod4", "Dcx"),
  "DL ExN" = c("Tbr1", "Sox5", "Bcl11b", "Fezf2", "Slc17a7"),
  "Satb2+ ExN" = c("Satb2", "Neurod2", "Neurod6", "Slc17a6"),
  "Tafa1+ ExN" = c("Tafa1", "Tafa2", "Mef2c", "Neurod2"),
  "Cajal-Retzius" = c("Reln", "Trp73", "Calb2", "Lhx5"),
  "LGE GABA" = c("Dlx1", "Dlx2", "Dlx5", "Dlx6", "Sp9", "Gad1", "Gad2"),
  "SPN" = c("Isl1", "Ebf1", "Foxp1", "Foxp2", "Rarb", "Tac1"),
  "MGE IN" = c("Nkx2-1", "Lhx6", "Sox6", "Maf", "Erbb4"),
  "Sim1+ dien glut" = c("Sim1", "Shox2", "Slc17a6", "Tcf7l2"),
  "Regional RG" = c("Pax3", "Pax7", "Otx2", "Rfx4", "Lrp2"),
  "Dien GABA" = c("Gbx1", "Gata3", "Gad1", "Gad2", "Lhx8"),
  "Thal/dien glut" = c("Syt13", "Ntng1", "Tcf7l2", "Lhx9", "Rora"),
  "Sox14+ dien GABA" = c("Sox14", "Pax7", "Gata3", "Otx2", "Lhx1"),
  "Meningeal/perivasc" = c("Col1a1", "Col1a2", "Pdgfrb", "Tbx18", "Cd248"),
  "Choroid plexus" = c("Ttr", "Folr1", "Htr2c", "Lmx1a"),
  "Microglia" = c("Cx3cr1", "Trem2", "C1qa", "Mrc1", "Aif1")
)

lineage_groups <- list(
  dorsal = c("RG1", "Cycling prog", "Mitotic prog", "IPC-newborn ExN", "DL ExN", "Satb2+ ExN", "Tafa1+ ExN", "Cajal-Retzius"),
  ventral = c("LGE GABA", "SPN", "MGE IN"),
  diencephalic = c("Sim1+ dien glut", "Regional RG", "Dien GABA", "Thal/dien glut", "Sox14+ dien GABA"),
  non_neural = c("Meningeal/perivasc", "Choroid plexus", "Microglia")
)

celltype_levels <- unique(c(unlist(lineage_groups), "Ambiguous neural", "Low quality"))
celltype_palette <- setNames(rep(c(
  "#377eb8", "#4daf4a", "#984ea3", "#ff7f00", "#a65628", "#f781bf", "#999999",
  "#e41a1c", "#66c2a5", "#ffd92f", "#8da0cb", "#e78ac3", "#a6d854", "#fc8d62",
  "#b3b3b3", "#1b9e77", "#7570b3", "#d95f02", "#80b1d3", "#fb8072", "#bebada"
), length.out = length(celltype_levels)), celltype_levels)
genotype_palette <- c(Control = "#1f77b4", Het = "#d95f02")
sex_palette <- c(Male = "#2b8cbe", Female = "#de2d7f")
litter_palette <- c(A_Run2 = "#1b9e77", B_prevRep1 = "#7570b3", C_prevRep2 = "#e6ab02")

theme_share <- function(base_size = 12) {
  theme_bw(base_size = base_size) +
    theme(
      plot.title = element_text(face = "bold"),
      plot.subtitle = element_text(color = "grey30"),
      legend.position = "right",
      panel.grid.minor = element_blank(),
      strip.background = element_rect(fill = "grey95", color = "grey65"),
      strip.text = element_text(face = "bold")
    )
}

safe_tsv <- function(x, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  readr::write_tsv(as.data.frame(x), path, na = "NA")
  invisible(path)
}

register_figure <- function(id, pdf, png, script, claim, classification) {
  old <- if (file.exists(FIGURE_INDEX) && file.info(FIGURE_INDEX)$size > 0) {
    suppressMessages(readr::read_tsv(FIGURE_INDEX, show_col_types = FALSE))
  } else tibble(figure_id = character(), pdf = character(), png = character(), script = character(), claim = character(), classification = character())
  old <- old %>% dplyr::filter(.data$figure_id != id)
  safe_tsv(bind_rows(old, tibble(figure_id = id, pdf = pdf, png = png, script = script, claim = claim, classification = classification)), FIGURE_INDEX)
}

save_plot <- function(plot, id, script, claim, classification = "descriptive", width = 8, height = 6, path = NULL) {
  rel <- path %||% paste0(id)
  pdf <- file.path(OUT$figures, paste0(rel, ".pdf"))
  png <- file.path(OUT$figures, paste0(rel, ".png"))
  dir.create(dirname(pdf), recursive = TRUE, showWarnings = FALSE)
  ggsave(pdf, plot, width = width, height = height, bg = "white", device = cairo_pdf, limitsize = FALSE)
  ggsave(png, plot, width = width, height = height, dpi = 300, bg = "white", limitsize = FALSE)
  register_figure(id, sub(paste0("^", ROOT, "/"), "", pdf), sub(paste0("^", ROOT, "/"), "", png), script, claim, classification)
  invisible(c(pdf = pdf, png = png))
}

# ---- publication-quality figure helpers (Nature-style) -----------------------
# 18-colour qualitative palette (colourblind-aware), enough for the 16-type atlas.
pub_palette <- c("#4C72B0","#DD8452","#55A868","#C44E52","#8172B3","#937860","#DA8BC3",
                 "#8C8C8C","#CCB974","#64B5CD","#2E5A88","#3F7F3F","#8C6D31","#843C39",
                 "#7B4173","#5254A3","#17BECF","#BCBD22")

theme_pub <- function(base_size = 11) {
  theme_classic(base_size = base_size) +
    theme(
      plot.title    = element_text(face = "bold", size = base_size + 2, hjust = 0),
      plot.subtitle = element_text(colour = "grey30", size = base_size),
      axis.text     = element_text(colour = "grey25"),
      axis.title    = element_text(colour = "grey10"),
      axis.ticks    = element_line(colour = "grey40", linewidth = 0.3),
      axis.line     = element_line(colour = "grey40", linewidth = 0.3),
      legend.title  = element_text(face = "bold", size = base_size - 1),
      legend.text   = element_text(size = base_size - 1),
      legend.key.size = unit(0.9, "lines"))
}

# Publication UMAP: sharp small points + boxed, repelled labels (Nature-style).
pub_umap <- function(obj, group_col, reduction = "umap", title = NULL, subtitle = NULL,
                     pt_size = 0.65, palette = NULL, label = TRUE, legend = FALSE) {
  emb <- as.data.frame(Seurat::Embeddings(obj, reduction)[, 1:2])
  colnames(emb) <- c("UMAP_1", "UMAP_2")
  emb$grp <- as.character(obj[[group_col, drop = TRUE]])
  grps <- sort(unique(emb$grp))
  cols <- palette %||% setNames(rep(pub_palette, length.out = length(grps)), grps)
  cent <- aggregate(cbind(UMAP_1, UMAP_2) ~ grp, data = emb, FUN = median)
  p <- ggplot(emb, aes(UMAP_1, UMAP_2, colour = grp)) +
    geom_point(size = pt_size, stroke = 0, alpha = 0.95, shape = 16) +
    scale_colour_manual(values = cols, name = NULL) +
    labs(title = title, subtitle = subtitle, x = "UMAP 1", y = "UMAP 2") +
    coord_fixed() + theme_pub() +
    guides(colour = guide_legend(override.aes = list(size = 2.5, alpha = 1)))
  if (label && requireNamespace("ggrepel", quietly = TRUE)) {
    p <- p + ggrepel::geom_label_repel(
      data = cent, aes(UMAP_1, UMAP_2, label = grp), inherit.aes = FALSE,
      colour = "black", fill = grDevices::adjustcolor("white", alpha.f = 0.9),
      size = 2.35, label.size = 0.13, label.r = unit(0.08, "lines"),
      box.padding = 0.35, point.padding = 0, segment.colour = "grey50",
      segment.size = 0.25, min.segment.length = 0, max.overlaps = Inf, seed = 42)
  }
  if (!legend) p <- p + theme(legend.position = "none")
  p
}

# Save at publication resolution: vector PDF (cairo) + high-dpi PNG, and register.
save_pub_plot <- function(plot, id, script = "", claim = "", classification = "descriptive",
                          width = 8, height = 7, dpi = 600) {
  pdf <- file.path(OUT$figures, paste0(id, ".pdf"))
  png <- file.path(OUT$figures, paste0(id, ".png"))
  dir.create(dirname(pdf), recursive = TRUE, showWarnings = FALSE)
  ggsave(pdf, plot, width = width, height = height, bg = "white", device = cairo_pdf, limitsize = FALSE)
  ggsave(png, plot, width = width, height = height, dpi = dpi, bg = "white", limitsize = FALSE)
  if (nzchar(script)) register_figure(id, sub(paste0("^", ROOT, "/"), "", pdf),
                                      sub(paste0("^", ROOT, "/"), "", png), script, claim, classification)
  invisible(c(pdf = pdf, png = png))
}

append_results_log <- function(block, status, observation, interpretation, speculation = "None.", limitations = "None.", files = character()) {
  lines <- c(
    paste0("## ", block), "", paste0("Status: ", status), paste0("Completed: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")), "",
    "### Observation", observation, "", "### Interpretation", interpretation, "", "### Speculation", speculation, "", "### Limitations", limitations
  )
  if (length(files)) lines <- c(lines, "", "### Files", paste0("- `", files, "`"))
  cat(paste0(paste(lines, collapse = "\n"), "\n\n"), file = RESULTS_LOG, append = TRUE)
}

capture_session <- function(stage) {
  path <- file.path(OUT$session, paste0(stage, "_sessionInfo.txt"))
  writeLines(c(paste("stage:", stage), "seed: 42", paste("timestamp:", Sys.time()), "", capture.output(sessionInfo())), path)
  invisible(path)
}

map_mouse_symbols <- function(ids) {
  ids <- unique(strip_ensembl_version(ids))
  if (!requireNamespace("AnnotationDbi", quietly = TRUE) || !requireNamespace("org.Mm.eg.db", quietly = TRUE)) return(setNames(ids, ids))
  out <- AnnotationDbi::mapIds(org.Mm.eg.db::org.Mm.eg.db, keys = ids, keytype = "ENSEMBL", column = "SYMBOL", multiVals = "first")
  out[is.na(out) | out == ""] <- names(out)[is.na(out) | out == ""]
  out
}

aggregate_sparse_rows <- function(mat, row_group) {
  row_group <- ifelse(is.na(row_group) | row_group == "", rownames(mat), row_group)
  f <- factor(row_group, levels = unique(row_group))
  mapper <- Matrix::sparseMatrix(i = as.integer(f), j = seq_along(f), x = 1, dims = c(nlevels(f), length(f)), dimnames = list(levels(f), rownames(mat)))
  mapper %*% mat
}

object_path <- function(stem, tier = NULL) file.path(OUT$objects, paste0(stem, if (!is.null(tier)) paste0("_", tier) else "", ".rds"))
detect_macs2 <- function() {
  candidates <- Sys.which("macs2")
  candidates <- candidates[nzchar(candidates) & file.exists(candidates)]
  if (!length(candidates)) stop("A working MACS2 executable was not found")
  candidates[1]
}
msg("Loaded relaxed SHARE-seq setup at ", ROOT, if (smoke_mode) " [SMOKE]" else "")
