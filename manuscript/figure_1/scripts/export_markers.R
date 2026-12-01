# S1D marker measurements from the exact barcodes displayed in Figure 1C.
suppressPackageStartupMessages(library(SeuratObject))
suppressPackageStartupMessages(library(Matrix))
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
fig1 <- dirname(dirname(normalizePath(script)))
figure_root <- dirname(fig1)
read_table <- function(path) read.delim(path, stringsAsFactors = FALSE)
cells <- read_table(file.path(fig1, "data/1C_atlas.tsv"))
stopifnot(nrow(cells) == 8593L, !anyDuplicated(cells$barcode),
          setequal(cells$litter, c("A_Run2", "B_prevRep1")))
obj <- readRDS(file.path(dirname(figure_root), "study/downstream/results/objects/03_final_annotated.rds"))
metadata <- obj[[]][cells$barcode, ]
stopifnot(identical(as.character(metadata$umap_label), cells$umap_label),
          identical(as.character(metadata$litter), cells$litter))
counts <- LayerData(obj, assay = "RNA", layer = "counts")[, cells$barcode, drop = FALSE]
groups <- list("Cycling"=c("Mki67","Top2a"),
               "RG1"=c("Cdon","Pax6","Emx1"), "RG2"=c("Egfr","Tnc","Lrp2","Aldh1l1"),
               "Dorsal lineage"=c("Neurog2","Eomes","Neurod2","Satb2","Slc17a6","Slc17a7","Trp73","Reln"),
               "Ventral lineage"=c("Dlx2","Sp9","Gad1","Gad2","Meis2"),
               "Developing SPN"=c("Isl1","Ebf1","Rarb","Foxp2"),
               "MGE lineages"=c("Lhx6","Erbb4","Lhx8","Adarb2"))
genes <- unname(unlist(groups))
# The cycling genes support the presence of dividing cells in ventral IPC.
# Their display group denotes a shared state across progenitor populations.
primary <- rep(c("Ventral IPC","RG1","RG2","Dorsal IPC","Cortical ExN","Dorsal IPC","Cortical ExN","Cajal-Retzius","Ventral IPC","SPN","MGE-CIN (Lhx6+)","MGE-pallidal (Lhx8+)"),
               c(2,3,4,2,2,1,1,2,5,4,2,2))
claims <- data.frame(gene=genes,target_population=primary)
confirmed <- read_table(file.path(fig1,"data/AB_confirmed_atlas_markers.tsv"))
evidence <- merge(claims,confirmed,by.x=c("gene","target_population"),by.y=c("gene","celltype"))
stopifnot(nrow(evidence)==length(genes),setequal(primary,unique(cells$umap_label)))
write.table(evidence[match(genes,evidence$gene),],file.path(fig1,"data/S1D_marker_evidence.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
totals <- Matrix::colSums(counts)
if (!all(genes %in% rownames(counts))) stop("Missing atlas features: ", paste(setdiff(genes, rownames(counts)), collapse = ", "))
stopifnot(all(totals > 0))
markers <- counts[genes, , drop = FALSE]
normalized <- markers %*% Matrix::Diagonal(x = 10000 / totals)
out <- do.call(rbind, lapply(unique(cells$umap_label), function(label) {
    keep <- cells$umap_label == label
    average <- Matrix::rowMeans(normalized[, keep, drop = FALSE])
    data.frame(celltype = label, gene = genes, marker_group = rep(names(groups), lengths(groups)),
               n = sum(keep), pct_detected = 100 * Matrix::rowMeans(markers[, keep, drop = FALSE] > 0),
               mean_per_10000 = average, log_mean_norm = log1p(average))
}))
original <- read_table(file.path(figure_root, "figure_set_v1/data/S1B_markers.tsv"))
matched <- merge(original, out, by = c("celltype", "gene"), suffixes = c("_orig", "_new"))
stopifnot(nrow(matched) == sum(original$gene %in% genes), nrow(out) == 9L * length(genes),
          all(matched$n_orig == matched$n_new),
          max(abs(matched$pct_detected_new - matched$pct_detected_orig)) < 1e-7,
          max(abs(matched$log_mean_norm_new - matched$log_mean_norm_orig)) < 1e-7)
write.table(out, file.path(fig1, "data/S1D_markers.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
