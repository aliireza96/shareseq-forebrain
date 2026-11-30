"""Select S1E genes from the existing embryo-paired RG2 versus RG1 edgeR analysis."""

import csv
import gzip
from collections import Counter
from pathlib import Path

review = Path(__file__).resolve().parents[1]
prior = (
    review.parents[1]
    / "study/downstream/results/telencephalic_only/supporting_analyses/exploratory_rg_identity/prior_analyses"
)
tables = prior / "rg_glial_primed_vs_dorsal_rg_pseudobulk_de/tables"


def read(path):
    with (gzip.open if path.suffix == ".gz" else open)(path, "rt") as src:
        return list(csv.DictReader(src, delimiter="\t"))


# Verify the paired input counts against the Figure 1 atlas in each embryo.
labels = {"RG1": "Dorsal_RG", "RG2": "Glial_primed_RG"}
atlas = read(review / "data/1C_atlas.tsv")
counts = Counter(
    (r["litter"], r["sex"], r["zygosity"], labels[r["umap_label"]])
    for r in atlas
    if r["umap_label"] in labels
)
profiles = read(tables / "pseudobulk_cell_counts.tsv")
assert len(counts) == len(profiles) == 16 and {k[0] for k in counts} == {
    "A_Run2",
    "B_prevRep1",
}
assert counts == {
    (r["litter"], r["sex"], r["zygosity"], r["rg_state"]): int(r["n_cells"])
    for r in profiles
}

groups = {
    "Dorsal / excitatory lineage": ["Emx1", "Pax6", "Neurog2", "Eomes", "Tbr1"],
    "Early ventral": ["Ascl1", "Dlx2", "Dlx6os1", "Meis1"],
    "Gliogenic / ventricular": ["Egfr", "Aldh1l1", "Lrp2", "Fabp7", "Tnc"],
}
results = {
    r["gene"]: r
    for r in read(tables / "RG_glial_primed_vs_Dorsal_RG_edgeR_QL_DE.tsv.gz")
}
output = []
for group, genes in groups.items():
    for gene in genes:
        r = results[gene]
        assert (
            int(r["n_sample_units"]) == 8
            and r["comparison"] == "RG (glial-primed) minus Dorsal RG"
        )
        output.append(
            dict(
                marker_group=group,
                gene=gene,
                log2FC_RG2_vs_RG1=r["logFC"],
                BH_FDR=r["BH_FDR"],
                n_embryos=r["n_sample_units"],
            )
        )
with (review / "data/S1E_RG1_RG2_markers.tsv").open("w") as out:
    writer = csv.DictWriter(
        out, fieldnames=output[0], delimiter="\t", lineterminator="\n"
    )
    writer.writeheader()
    writer.writerows(output)
