# Canonical display labels for the telencephalic-only E14.5 SHARE-seq atlas.
#
# These names change presentation and table labels only. They do not change
# cluster membership, cell inclusion, statistical models, or numerical results.

TELENCEPHALIC_RENAME_MAP <- c(
  "RG1" = "RG1",
  "RG2" = "RG2",
  "Dorsal IPC" = "Dorsal IPC",
  "Ventral IPC" = "Ventral IPC",
  "SPN" = "SPN",
  "MGE-CIN (Lhx6+)" = "MGE-CIN (Lhx6+)",
  "MGE-pallidal (Lhx8+)" = "MGE-pallidal (Lhx8+)",
  "RG (glial-primed)" = "RG2",
  "Dorsal RG" = "RG1",
  "IPC / newborn ExN" = "Dorsal IPC",
  "Cortical ExN" = "Cortical ExN",
  "LGE/CGE GABA neuroblast" = "Ventral IPC",
  "Striatal MSN" = "SPN",
  "MGE interneuron" = "MGE-CIN (Lhx6+)",
  "Diencephalic GABA (Gbx1)" = "MGE-pallidal (Lhx8+)",
  "Cajal-Retzius" = "Cajal-Retzius"
)

TELENCEPHALIC_TYPE_ORDER <- c(
  "RG1",
  "RG2",
  "Dorsal IPC",
  "Cortical ExN",
  "Cajal-Retzius",
  "Ventral IPC",
  "SPN",
  "MGE-CIN (Lhx6+)",
  "MGE-pallidal (Lhx8+)"
)

TELENCEPHALIC_PALETTE <- c(
  "RG1" = "#4C72B0",
  "RG2" = "#8172B3",
  "Dorsal IPC" = "#55A868",
  "Cortical ExN" = "#C44E52",
  "Cajal-Retzius" = "#CCB974",
  "Ventral IPC" = "#64B5CD",
  "SPN" = "#DD8452",
  "MGE-CIN (Lhx6+)" = "#DA8BC3",
  "MGE-pallidal (Lhx8+)" = "#937860"
)

# Exact aliases found in older telencephalic-only output tables and scripts.
TELENCEPHALIC_DISPLAY_ALIASES <- c(
  "RG1" = "RG1",
  "RG2" = "RG2",
  "Dorsal IPC" = "Dorsal IPC",
  "Ventral IPC" = "Ventral IPC",
  "SPN" = "SPN",
  "MGE-CIN (Lhx6+)" = "MGE-CIN (Lhx6+)",
  "MGE-pallidal (Lhx8+)" = "MGE-pallidal (Lhx8+)",
  "Dorsal RG" = "RG1",
  "RG (glial-primed)" = "RG2",
  "Glial-primed RG" = "RG2",
  "IPC / newborn ExN" = "Dorsal IPC",
  "IPC (newborn ExN)" = "Dorsal IPC",
  "LGE/CGE GABA neuroblast" = "Ventral IPC",
  "LGE/CGE immature GABA neuron" = "Ventral IPC",
  "LGE/CGE immature GABA" = "Ventral IPC",
  "LGE/CGE immature" = "Ventral IPC",
  "LGE/CGE neuroblast" = "Ventral IPC",
  "Striatal MSN" = "SPN",
  "MGE2 (Adarb2+)" = "MGE-pallidal (Lhx8+)",
  "MGE-pallidal GABA (Adarb2hi/Lhx8+)" = "MGE-pallidal (Lhx8+)",
  "MGE-pallidal GABA" = "MGE-pallidal (Lhx8+)"
)

relabel_telencephalic_exact <- function(x) {
  out <- as.character(x)
  matched <- match(out, names(TELENCEPHALIC_DISPLAY_ALIASES))
  replace <- !is.na(matched)
  out[replace] <- unname(TELENCEPHALIC_DISPLAY_ALIASES[matched[replace]])
  out
}
