#!/usr/bin/env Rscript

# Normalization: ATAC structure uses TF-IDF/LSI. RNA identity remains SCT-based.
# GeneActivity is retained on the raw count scale for pseudobulk summaries.
#
# Cell set (2026-06-21): ATAC inherits the RNA-passing cell set. ATAC is Run2-only
# by data quality (prev1 fragments are forbidden at ~0.4% FRiP; prev2 has no ATAC),
# so "all RNA-passing cells" = all Run2 cells in the final atlas, with NO additional
# ATAC fragment threshold. The >=200 / >=500 tiers are reported as sensitivity counts
# only, not used to drop cells from the analytical object.

suppressPackageStartupMessages({
  library(Seurat); library(Signac); library(Matrix); library(data.table)
  library(dplyr); library(tidyr); library(ggplot2)
  library(GenomicRanges); library(GenomeInfoDb)
  library(EnsDb.Mmusculus.v79); library(BSgenome.Mmusculus.UCSC.mm10)
})

script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1]
script_dir <- if (length(script_arg) && !is.na(script_arg)) {
  dirname(normalizePath(sub("^--file=", "", script_arg), mustWork = TRUE))
} else {
  "study/downstream/scripts"
}
source(file.path(script_dir, "00_setup.R"))
set.seed(42)
script_name <- "09_atac_build_peaks.R"

stop_missing(c(INPUT$run2_fragments, object_path("03_final_annotated", NULL)))
standard_chr <- paste0("chr", c(1:19, "X"))
force_ucsc <- function(gr) {
  old <- seqlevels(gr); new <- ifelse(startsWith(old, "chr"), old, paste0("chr", old)); new[new == "chrMT"] <- "chrM"
  if (!identical(old, new)) gr <- renameSeqlevels(gr, setNames(new, old))
  gr
}

be <- new.env(parent = emptyenv())
utils::data("blacklist_mm10", package = "Signac", envir = be)
blacklist <- keepSeqlevels(force_ucsc(be$blacklist_mm10), intersect(seqlevels(force_ucsc(be$blacklist_mm10)), standard_chr), pruning.mode = "coarse")
annotation <- force_ucsc(Signac::GetGRangesFromEnsDb(EnsDb.Mmusculus.v79))
annotation <- keepSeqlevels(annotation, intersect(seqlevels(annotation), standard_chr), pruning.mode = "coarse")
genome(annotation) <- "mm10"
seqinfo_mm10 <- keepSeqlevels(seqinfo(BSgenome.Mmusculus.UCSC.mm10), standard_chr, pruning.mode = "coarse")

# ---- RNA-passing Run2 cell set (no ATAC threshold) --------------------------
obj <- readRDS(object_path("03_final_annotated", NULL))
run2_cells <- colnames(obj)[as.character(obj$litter) == "A_Run2"]
obj <- subset(obj, cells = run2_cells)
stopifnot(all(as.character(obj$litter) == "A_Run2"))
md <- obj[[]]; md$cell <- rownames(md); md$raw_barcode <- sub("^run2_", "", md$cell)
msg("ATAC cell set: ", ncol(obj), " Run2 RNA-passing cells (all kept; min atac_nfrag = ",
    min(obj$atac_nfrag, na.rm = TRUE), ", median = ", median(obj$atac_nfrag, na.rm = TRUE), ")")
if (smoke_mode) {
  set.seed(42)
  keep <- unlist(lapply(split(md$cell, md$sample), function(x) sample(x, min(150L, length(x)))))
  obj <- subset(obj, cells = keep); md <- obj[[]]; md$cell <- rownames(md); md$raw_barcode <- sub("^run2_", "", md$cell)
}

atac_dir <- file.path(OUT$atac)
frag_dir <- file.path(atac_dir, "fragments")
bed_dir <- file.path(atac_dir, "peak_source_beds")
macs_dir <- file.path(atac_dir, "macs2")
dir.create(frag_dir, recursive = TRUE, showWarnings = FALSE); dir.create(bed_dir, recursive = TRUE, showWarnings = FALSE); dir.create(macs_dir, recursive = TRUE, showWarnings = FALSE)

map_path <- file.path(frag_dir, "09_relaxed_run2_barcode_map.tsv")
write.table(md[, c("raw_barcode", "cell")], map_path, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
fragment_path <- file.path(frag_dir, "09_relaxed_run2_all_rna.fragments.tsv.gz")
if (!file.exists(fragment_path) || !file.exists(paste0(fragment_path, ".tbi"))) {
  awk_program <- "'BEGIN{FS=OFS=\"\\t\"} NR==FNR{m[$1]=$2;next} ($4 in m){$4=m[$4];print}'"
  cmd <- paste("gzip -cd", shQuote(INPUT$run2_fragments), "| awk", awk_program, shQuote(map_path), "- | bgzip -c >", shQuote(fragment_path))
  if (system(cmd) != 0L) stop("Failed to construct relaxed Run2 fragment file")
  if (system2("tabix", c("-f", "-p", "bed", shQuote(fragment_path))) != 0L) stop("Failed to index relaxed Run2 fragment file")
}

# peak-source pseudobulks: per sample + per cell type (uses all cells)
sample_members <- md %>% transmute(cell, source_type = "sample", source_id = paste0("sample__", sample))
celltype_members <- md %>% group_by(celltype) %>% mutate(source_cells = n(), source_fragments = sum(atac_nfrag, na.rm = TRUE)) %>% ungroup() %>% dplyr::filter(source_cells >= 50, source_fragments >= 5000) %>% transmute(cell, source_type = "celltype", source_id = paste0("celltype__", gsub("[^A-Za-z0-9]+", "_", celltype)))
members_long <- bind_rows(sample_members, celltype_members) %>% distinct()
source_summary <- members_long %>% left_join(md %>% dplyr::select(cell, atac_nfrag), by = "cell") %>% group_by(source_type, source_id) %>% summarise(cells = n_distinct(cell), fragments = sum(atac_nfrag, na.rm = TRUE), .groups = "drop")
safe_tsv(source_summary, file.path(OUT$tables, "09_peak_source_summary.tsv"))
members <- members_long %>% group_by(cell) %>% summarise(source_ids = paste(sort(unique(source_id)), collapse = ","), .groups = "drop")
membership_path <- file.path(atac_dir, "09_cell_to_peak_sources.tsv")
write.table(members, membership_path, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)

flag <- file.path(bed_dir, "complete.flag")
if (!file.exists(flag)) {
  awk_split <- paste0("'BEGIN{FS=OFS=\"\\t\"} NR==FNR{g[$1]=$2;next} ($4 in g){split(g[$4],a,\",\");for(i in a){out=outdir \"/\" a[i] \".bed\";print $1,$2,$3 >> out}}'")
  cmd <- paste("gzip -cd", shQuote(fragment_path), "| awk -v", paste0("outdir=", shQuote(bed_dir)), awk_split, shQuote(membership_path), "-")
  if (system(cmd) != 0L) stop("Failed to split peak-source BED files")
  file.create(flag)
}

macs2 <- detect_macs2()
call_one <- function(source_id) {
  bed <- file.path(bed_dir, paste0(source_id, ".bed")); out <- file.path(macs_dir, source_id); summit <- file.path(out, paste0(source_id, "_summits.bed"))
  if (file.exists(summit)) return(data.frame(source_id = source_id, status = "existing", summit = summit))
  if (!file.exists(bed) || file.info(bed)$size == 0) return(data.frame(source_id = source_id, status = "missing_bed", summit = NA_character_))
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  args <- paste("env PYTHONNOUSERSITE=1", shQuote(macs2), "callpeak -t", shQuote(bed), "-f BED -g mm --nomodel --nolambda --keep-dup all --call-summits -q 0.01 -n", shQuote(source_id), "--outdir", shQuote(out))
  status <- system(args)
  data.frame(source_id = source_id, status = ifelse(status == 0L && file.exists(summit), "called", paste0("failed_", status)), summit = ifelse(file.exists(summit), summit, NA_character_))
}
macs_status <- bind_rows(lapply(source_summary$source_id, call_one))
macs_status$macs2 <- macs2
safe_tsv(macs_status, file.path(OUT$tables, "09_macs2_status.tsv"))
summit_files <- macs_status$summit[macs_status$status %in% c("called", "existing") & file.exists(macs_status$summit)]
if (!length(summit_files)) stop("No MACS2 summits were produced")

summits <- bind_rows(lapply(summit_files, function(path) {
  x <- fread(path, header = FALSE, select = 1:3)
  if (!nrow(x)) return(data.frame())
  data.frame(source_id = basename(dirname(path)), chr = as.character(x[[1]]), summit0 = as.integer(x[[2]]))
})) %>% dplyr::filter(chr %in% standard_chr)
summit_gr <- GRanges(summits$chr, IRanges(start = pmax(1L, summits$summit0 + 1L - 150L), end = summits$summit0 + 1L + 150L), source_id = summits$source_id)
pre_blacklist <- length(summit_gr)
summit_gr <- subsetByOverlaps(summit_gr, blacklist, invert = TRUE)
peaks <- sort(reduce(summit_gr, ignore.strand = TRUE))
names(peaks) <- paste0(seqnames(peaks), "-", start(peaks), "-", end(peaks))
saveRDS(peaks, file.path(atac_dir, "09_consensus_peaks.rds"), compress = TRUE)
write.table(data.frame(chr = seqnames(peaks), start0 = start(peaks) - 1L, end = end(peaks), peak = names(peaks)), file.path(atac_dir, "09_consensus_peaks.bed"), sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
safe_tsv(data.frame(sources = nrow(source_summary), summits_before_blacklist = pre_blacklist, summits_after_blacklist = length(summit_gr), blacklist_removed = pre_blacklist - length(summit_gr), consensus_peaks = length(peaks)), file.path(OUT$tables, "09_peak_catalog_qc.tsv"))

cells_named <- md$cell; names(cells_named) <- md$cell
fragments <- CreateFragmentObject(fragment_path, cells = cells_named, validate.fragments = FALSE, verbose = TRUE)
peak_counts <- FeatureMatrix(fragments = fragments, features = peaks, cells = md$cell, process_n = 2000, verbose = TRUE)
chrom_assay <- CreateChromatinAssay(counts = peak_counts, ranges = peaks, genome = seqinfo_mm10, fragments = fragments, annotation = annotation, min.cells = 0)
obj[["ATAC"]] <- chrom_assay
obj$FRiP_consensus <- obj$nCount_ATAC / pmax(obj$atac_nfrag, 1)
DefaultAssay(obj) <- "ATAC"
obj <- NucleosomeSignal(obj, verbose = TRUE)
obj <- TSSEnrichment(obj, fast = TRUE, verbose = TRUE)
gene_activity <- GeneActivity(obj, assay = "ATAC", extend.upstream = 2000, verbose = TRUE)
obj[["GeneActivity"]] <- CreateAssayObject(counts = gene_activity)

# ---- analytical embedding on ALL cells (no fragment threshold) ---------------
obj <- RunTFIDF(obj)
obj <- FindTopFeatures(obj, min.cutoff = "q0")
obj <- RunSVD(obj, n = 50)
obj <- RunUMAP(obj, reduction = "lsi", dims = 2:30, reduction.name = "atac.umap", reduction.key = "ATACUMAP_", seed.use = 42)
if ("harmony" %in% Reductions(obj)) {
  rna_dims <- seq_len(min(30L, ncol(Embeddings(obj, "harmony"))))
  atac_dims <- seq.int(2L, min(30L, ncol(Embeddings(obj, "lsi"))))
  obj <- FindMultiModalNeighbors(obj, reduction.list = list("harmony", "lsi"), dims.list = list(rna_dims, atac_dims), modality.weight.name = c("RNA.weight", "ATAC.weight"))
  obj <- RunUMAP(obj, nn.name = "weighted.nn", reduction.name = "wnn.umap", reduction.key = "WNNUMAP_", seed.use = 42)
}
saveRDS(obj, object_path("09_run2_multiomic_all_rna"), compress = TRUE)

# sensitivity tiers reported as counts only (cells are NOT dropped)
tier_status <- data.frame(
  tier = c("all_rna", "ge200_sensitivity", "ge500_sensitivity"),
  cells = c(ncol(obj), sum(obj$atac_nfrag >= 200, na.rm = TRUE), sum(obj$atac_nfrag >= 500, na.rm = TRUE)),
  fragment_minimum = c(0, 200, 500),
  note = c("analytical set (all RNA-passing Run2 cells)", "sensitivity count only", "sensitivity count only")
)
safe_tsv(tier_status, file.path(OUT$tables, "09_atac_tier_status.tsv"))

qc <- obj[[]] %>% as.data.frame() %>% rownames_to_column("cell") %>% group_by(sample, sex, zygosity) %>% summarise(cells = n(), ge200 = sum(atac_nfrag >= 200), ge500 = sum(atac_nfrag >= 500), median_fragments = median(atac_nfrag), median_peak_fragments = median(nCount_ATAC), median_FRiP = median(FRiP_consensus), median_TSS = median(TSS.enrichment, na.rm = TRUE), median_nucleosome = median(nucleosome_signal, na.rm = TRUE), .groups = "drop")
safe_tsv(qc, file.path(OUT$tables, "09_atac_qc_by_sample.tsv"))

p <- DimPlot(obj, reduction = "atac.umap", group.by = "umap_label", pt.size = 0.3) + theme_share(12) + ggtitle(paste0("Run2 ATAC UMAP, all ", ncol(obj), " RNA-passing cells"))
save_plot(p, "09_atac_umap_celltype", script_name, "ATAC structure broadly validates RNA-defined identities (all cells)", "exploratory", 10, 8)
p_frip <- ggplot(obj[[]], aes(sample, FRiP_consensus, fill = zygosity)) + geom_boxplot(outlier.size = 0.15) + scale_fill_manual(values = genotype_palette) + theme_share(12) + theme(axis.text.x = element_text(angle = 30, hjust = 1)) + labs(title = "Run2 ATAC FRiP on the fixed consensus catalog", x = NULL, y = "Fraction of fragments in peaks")
save_plot(p_frip, "09_atac_frip", script_name, "Run2 ATAC depth and FRiP across samples", "QC", 8, 6)

capture_session("09_atac_build_peaks")
append_results_log(
  "09 Run2 ATAC catalog on all RNA-passing cells",
  "complete",
  paste0("Built one fixed catalog of ", length(peaks), " blacklist-filtered peaks from all RNA-defined Run2 cells, ",
         "and built the analytical multiomic object on ALL ", ncol(obj), " Run2 RNA-passing cells (no ATAC fragment ",
         "threshold). >=200 and >=500 fragment tiers are reported as sensitivity counts only."),
  "Per the SHARE-seq design, ATAC inherits the RNA-passing cell set; all cells contribute to peak discovery, the consensus matrix, and downstream chromVAR / DORC / differential accessibility.",
  "Keeping all cells maximizes aggregate ATAC signal; per-cell embeddings of the sparsest cells are noisier but average out in cell-type-by-genotype aggregation.",
  "ATAC is single-litter (Run2; prev1 forbidden at ~0.4% FRiP, prev2 absent). Male Control (519 cells) is the most cell-limited arm, so all ATAC genotype contrasts are exploratory.",
  c("results/tables/09_peak_catalog_qc.tsv", "results/tables/09_atac_tier_status.tsv", "results/objects/09_run2_multiomic_all_rna.rds")
)
msg("09 complete")
