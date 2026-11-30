"""Compare the six plotted ATAC terms with the combined-sex RNA results behind Figure 3."""
from pathlib import Path

import pandas as pd


root = Path(__file__).resolve().parents[1]
figure3 = root.parent / "figure_3/data"
rna_dir = root.parents[1] / "study/figure_inputs/figure_3/all_cell_types/nucleus_sensitivity/two_litter/data"
out = root / "tables/proposal"

atac = pd.read_csv(out / "4C_plotted_terms.tsv", sep="\t")
rna = pd.read_csv(rna_dir / "nucleus_GO.tsv.gz", sep="\t").query('arm == "Combined"')
illustrated = pd.read_csv(figure3 / "3A_rows.tsv", sep="\t")

# Record every available combined RNA test for an identical GO ID. Preserve ATAC
# terms absent from the tested RNA universe, with empty RNA columns.
comparisons = atac.assign(rna_GO=atac.GO, relationship="Same GO term").merge(
    rna, left_on="rna_GO", right_on="pathway", how="left", validate="one_to_many"
)

# These related terms are the ones explicitly compared in the figure guide.
related = {
    "GO:0008284": [("RG1", "GO:0072089"), ("RG1", "GO:0061351")],
    "GO:0032886": [("Cortical ExN", "GO:0051225")],
    "GO:0022409": [("RG2", "GO:0098742")],
}
rows = []
for atac_go, pairs in related.items():
    for pop, rna_go in pairs:
        rows.append((atac_go, pop, rna_go))
crosswalk = pd.DataFrame(rows, columns=["GO", "population", "rna_GO"])
other = crosswalk.merge(atac, on="GO", validate="many_to_one").merge(
    rna, left_on=["population", "rna_GO"], right_on=["population", "pathway"],
    validate="one_to_one"
)
assert len(other) == len(rows)
other["relationship"] = "Related GO term shown in Figure 3"
d = pd.concat([comparisons, other], ignore_index=True)
names = illustrated.set_index("pathway").term.to_dict()
d["rna_term"] = [name if rel == "Same GO term" else names[k]
                 for name, rel, k in zip(d.term, d.relationship, d.rna_GO)]
d["shared_genes"] = [
    ", ".join(sorted(set(a.split(", ")) & set(str(r).split("/"))))
    for a, r in zip(d.genes, d.leadingEdge)
]
d = d.rename(columns={"GO":"ATAC_GO", "term":"ATAC_term", "direction":"ATAC_direction",
                      "p":"ATAC_nominal_P", "FDR":"ATAC_FDR", "NES":"RNA_NES",
                      "pval":"RNA_nominal_P", "padj":"RNA_FDR"})
cols = ["ATAC_GO","ATAC_term","ATAC_direction","ATAC_nominal_P","ATAC_FDR","relationship",
        "rna_GO","rna_term","population","RNA_NES","RNA_nominal_P","RNA_FDR","shared_genes"]
d[cols].to_csv(out / "4C_Figure3_RNA_comparison.tsv", sep="\t", index=False, na_rep="NA")
