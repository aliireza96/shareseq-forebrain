"""Supplementary Table S3: every gene hit per cell type (four-pair analysis) as an Excel workbook,
one sheet per population plus a README sheet. Input: data/Table_S3_gene_hits.tsv."""
from pathlib import Path
import pandas as pd

here = Path(__file__).resolve().parents[1]
t = pd.read_csv(here / "data/Table_S3_gene_hits.tsv", sep="\t").rename(columns={
    "Combined": "effect_all_four_pairs", "nucleus_gene_BH_Combined": "BH_FDR", "A_Run2|Female": "effect_A_female",
    "A_Run2|Male": "effect_A_male", "B_prevRep1|Female": "effect_B_female", "B_prevRep1|Male": "effect_B_male",
    "pairs_same_sign": "pairs_same_direction"})
readme = pd.DataFrame({
    "column": ["population", "direction", "gene", "effect_all_four_pairs", "BH_FDR", "effect_A_female ... effect_B_male",
               "pairs_same_direction", "cross_lineage", "single_pair", "clean"],
    "meaning": ["Cell type", "Higher or lower in Het", "Gene symbol",
                "AUC - 0.5 (probability that a Het nucleus exceeds a depth-matched Control nucleus, minus 0.5); four within-litter embryo pairs combined by matched mass",
                "Benjamini-Hochberg FDR across genes in that population (nucleus level)",
                "The same effect within one litter (A, B) and sex pair",
                "Number of the four embryo pairs with the same sign as the combined effect",
                "Control expression in this population below 25% of its highest Control expression among the nine populations",
                "Female and male arms differ in sign, or the smaller is below 25% of the larger",
                "Neither flag (technical features were removed beforehand)"]})
with pd.ExcelWriter(here / "Table_S3_gene_hits.xlsx") as w:
    readme.to_excel(w, sheet_name="README", index=False)
    for pop, x in t.groupby("population", sort=False):
        x.drop(columns="population").to_excel(w, sheet_name=pop.replace(" (Lhx6+)", "").replace(" (Lhx8+)", "")[:31], index=False)
print(len(t), "rows")
