"""Four-pair analysis: verification, female vs male agreement, hit counts, key programs.

1. Verification: the A_Run2 arm must equal the litter A analysis's Combined arm, gene by
   gene, for genes eligible in both (the statistic for a gene depends only on that gene).
2. Female vs male agreement per population, under litter A only and under all four pairs:
   Spearman of female vs male gene z (all eligible genes) and pathway NES (all terms), and the
   share of combined hits whose female and male signs agree.
3. Hits per population (combined BH < 0.05) and key programs.
Run with /usr/bin/python3 after nucleus_gsea_two_litter.R.
"""
from pathlib import Path
import numpy as np
import pandas as pd

root = Path(__file__).resolve().parents[1]
ns = root.parent
data, base = root / "data", ns / "data"
ORDER = ["RG1", "RG2", "Dorsal IPC", "Ventral IPC", "Cortical ExN", "SPN", "MGE-CIN (Lhx6+)", "MGE-pallidal (Lhx8+)", "Cajal-Retzius"]
KEY = {"GO:0007416": "synapse assembly", "GO:0007215": "glutamate receptor signaling pathway",
       "GO:0098742": "cell-cell adhesion via plasma-membrane adhesion molecules", "GO:0001764": "neuron migration",
       "GO:0072089": "stem cell proliferation", "GO:0007224": "smoothened signaling pathway",
       "GO:0006260": "DNA replication", "GO:0006302": "double-strand break repair",
       "GO:0000077": "DNA damage checkpoint signaling", "GO:0042063": "gliogenesis"}

g4 = pd.read_csv(data / "nucleus_gene_ranks.tsv.gz", sep="\t")
g1 = pd.read_csv(base / "nucleus_gene_ranks.tsv.gz", sep="\t")

# 1. verification
a = g4[g4.arm == "A_Run2"].merge(g1[g1.arm == "Combined"], on=["population", "gene"], suffixes=("_4", "_A"))
dz, de = (a.z_4 - a.z_A).abs().max(), (a.auc_minus_half_4 - a.auc_minus_half_A).abs().max()
print(f"verification: {len(a)} gene x population rows; max |dz| {dz:.2e}; max |d effect| {de:.2e}")
assert dz < 1e-8 and de < 1e-9, "A_Run2 arm does not reproduce the litter A analysis"


go4 = pd.read_csv(data / "nucleus_GO.tsv.gz", sep="\t")
go1 = pd.read_csv(base / "nucleus_GO.tsv.gz", sep="\t")
rows = []
for label, g, go in [("litter A only", g1, go1), ("four pairs", g4, go4)]:
    gz = g.pivot_table(index=["population", "gene"], columns="arm", values="z")
    gq = g.pivot_table(index=["population", "gene"], columns="arm", values="nucleus_gene_BH")
    pn = go.pivot_table(index=["population", "pathway"], columns="arm", values="NES")
    pq = go.pivot_table(index=["population", "pathway"], columns="arm", values="padj")
    for pop in ORDER:
        z, q = gz.loc[pop], gq.loc[pop]
        n, p = pn.loc[pop], pq.loc[pop]
        gh = q.Combined < 0.05
        ph = p.Combined < 0.05
        r = {"analysis": label, "population": pop,
             "gene_female_male_spearman": z.Female.corr(z.Male, method="spearman"),
             "gene_hits": int(gh.sum()), "gene_hits_same_sex_sign": int((np.sign(z.Female[gh]) == np.sign(z.Male[gh])).sum()),
             "pathway_female_male_spearman": n.Female.corr(n.Male, method="spearman"),
             "pathway_hits": int(ph.sum()), "pathway_hits_same_sex_sign": int((np.sign(n.Female[ph]) == np.sign(n.Male[ph])).sum()),
             "pathway_hits_male_FDR05_opposite": int(((np.sign(n.Female[ph]) != np.sign(n.Male[ph])) & (p.Male[ph] < 0.05)).sum())}
        rows.append(r)
agree = pd.DataFrame(rows)
for c in ["gene_hits", "pathway_hits"]:
    agree[c.replace("hits", "same_sign_pct")] = (100 * agree[c + "_same_sex_sign"] / agree[c].replace(0, np.nan)).round(0)
agree.to_csv(data / "sex_agreement.tsv", sep="\t", index=False)

mass4 = g4[g4.arm.isin(["Female", "Male"])].groupby(["population", "arm"]).matched_mass.first().unstack()
mass4.to_csv(data / "matched_mass_by_sex.tsv", sep="\t")

k = go4[go4.pathway.isin(KEY) & go4.arm.isin(["Combined", "Female", "Male", "A_Run2", "B_prevRep1"])].copy()
k["term"] = k.pathway.map(KEY)
kt = k.pivot_table(index=["population", "term"], columns="arm", values=["NES", "padj"]).round(3)
kt.columns = [f"{a}_{b}" for a, b in kt.columns]
kt = kt.reset_index()
kt = kt[kt.population.isin(["RG1", "RG2", "Ventral IPC", "Dorsal IPC", "Cortical ExN"])]
kt.to_csv(data / "key_programs.tsv", sep="\t", index=False)

pd.set_option("display.width", 250, "display.max_rows", 200, "display.max_columns", 30)
print(agree.round(2).to_string(index=False))
print(mass4.to_string())
print(kt.to_string(index=False))
