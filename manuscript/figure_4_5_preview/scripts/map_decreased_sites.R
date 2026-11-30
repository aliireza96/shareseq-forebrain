# Summarize the existing litter A female screen by unique motif-bearing ATAC peak.
suppressPackageStartupMessages(library(data.table))
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
preview <- dirname(dirname(normalizePath(script)))
screen <- file.path(dirname(preview), "figure_5/ctcf_peak_locations/broader_screen")
tables <- file.path(preview, "tables")

depth <- fread(file.path(screen, "depth_balanced_site_effects.tsv.gz"))[
  litter == "A" & sex == "Female" & motif == TRUE & pooled_cells >= 5 - 1e-8]
qc <- fread(file.path(screen, "discovery/QC_sensitivity.tsv.gz"))
eligible <- merge(depth, qc[QC_support >= 3 - 1e-8], by = c("population", "feature"))
candidates <- fread(file.path(tables, "female_ATAC_candidates.tsv"))[motif == TRUE]
stopifnot(!anyDuplicated(eligible, by = c("population", "feature")),
          nrow(candidates[!eligible, on = .(population, feature)]) == 0L)
eligible[candidates, on = .(population, feature), direction := sign(i.log2_ATAC)]

sites <- eligible[, .(
  eligible_populations = .N,
  populations_lower = sum(direction == -1, na.rm = TRUE),
  populations_higher = sum(direction == 1, na.rm = TRUE),
  lower_in = paste(sort(population[which(direction == -1)]), collapse = ", "),
  higher_in = paste(sort(population[which(direction == 1)]), collapse = ", ")
), by = .(feature, chip, chromhmm, within_2kb_TSS, near_boundary_5kb)]
stopifnot(!anyDuplicated(sites$feature))
links <- fread(file.path(screen, "discovery/peak_gene_links.tsv.gz"))[, .(
  promoter_genes = paste(sort(unique(gene[promoter])), collapse = ", "),
  contact_genes = paste(sort(unique(gene[!is.na(contact_kb)])), collapse = ", ")
), by = feature]
sites <- merge(sites, links, by = "feature", all.x = TRUE)
sites[, chromatin_state_class := fcase(
  is.na(chromhmm), "unassigned", startsWith(chromhmm, "Pr-"), "promoter",
  startsWith(chromhmm, "En-"), "enhancer", default = "other")]
sites[, direction_group := fcase(
  populations_lower > 0 & populations_higher > 0, "Both directions",
  populations_lower > 0, "Lower only",
  populations_higher > 0, "Higher only",
  default = "Below threshold")]
setorder(sites, -chip, direction_group, feature)
fwrite(sites, file.path(tables, "CTCF_motif_peak_locations.tsv"), sep = "\t", na = "NA")

summarize_locations <- function(x) list(
  sites = nrow(x), promoter = sum(x$chromatin_state_class == "promoter"),
  enhancer = sum(x$chromatin_state_class == "enhancer"),
  other = sum(!x$chromatin_state_class %in% c("promoter", "enhancer")),
  near_tss = sum(x$within_2kb_TSS), near_boundary = sum(x$near_boundary_5kb))
supported <- sites[chip == TRUE]
groups <- supported[, summarize_locations(.SD), by = direction_group]
overall <- as.data.table(summarize_locations(supported))[, direction_group := "All eligible"]
groups <- rbind(groups, overall, use.names = TRUE)
stopifnot(sum(groups[direction_group != "All eligible", sites]) == nrow(supported),
          all(groups$promoter + groups$enhancer + groups$other == groups$sites))
fwrite(groups, file.path(tables, "CTCF_direction_locations.tsv"), sep = "\t")
print(groups)
