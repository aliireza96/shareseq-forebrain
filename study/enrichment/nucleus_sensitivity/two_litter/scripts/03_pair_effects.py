"""Per-pair effects (AUC - 0.5) for named program genes in the four-pair analysis, and the
share of leading-edge genes of key terms that move the same way in each pair.
Run with /usr/bin/python3 after nucleus_gsea_two_litter.R."""
from pathlib import Path
import numpy as np, pandas as pd
root = Path(__file__).resolve().parents[1]; data = root / "data"
g = pd.read_csv(data / "nucleus_gene_ranks.tsv.gz", sep="\t")
pairs = ["A_Run2|Female", "A_Run2|Male", "B_prevRep1|Female", "B_prevRep1|Male"]
w = g.pivot_table(index=["population", "gene"], columns="arm", values="auc_minus_half")
q = g[g.arm == "Combined"].set_index(["population", "gene"]).nucleus_gene_BH
GENES = {"RG1": ["Gli2", "Gli3", "Prdm16", "Rbpj", "Cux1", "Creb5", "Megf10", "Ptch1", "Notch1", "Nes", "Sox9", "Myt1l", "Celf4", "Ank3"],
         "RG2": ["Ptch1", "Msi2", "Zbtb20", "Gli2", "Gli3", "Prdm16", "Myt1l", "Dcc", "Nrxn1", "Tenm2"],
         "Ventral IPC": ["Tet3", "Gria2", "Rbfox1", "Csmd1", "Tenm2", "Nnat"],
         "SPN": ["Ebf1", "Top2a", "Diaph3"], "MGE-CIN (Lhx6+)": ["Arx", "Dab1", "Cntnap2", "Pcdh7", "Lhx6"],
         "Cortical ExN": ["Auts2", "Ctnna2", "Cdh13", "Tenm2"]}
rows = []
for pop, gs in GENES.items():
    for gene in gs:
        if (pop, gene) not in w.index: continue
        r = w.loc[(pop, gene)]
        rows.append({"population": pop, "gene": gene, "combined": r.Combined, "BH": q.get((pop, gene), np.nan),
                     **{p: r.get(p, np.nan) for p in pairs},
                     "pairs_same_sign": int(sum(np.sign(r.get(p, 0)) == np.sign(r.Combined) for p in pairs))})
t = pd.DataFrame(rows); t.to_csv(data / "pair_effects_named_genes.tsv", sep="\t", index=False)
pd.set_option("display.width", 220)
print(t.round(3).to_string(index=False))
go = pd.read_csv(data / "nucleus_GO.tsv.gz", sep="\t")
out = []
for pop, term, name in [("RG1", "GO:0072089", "stem cell proliferation"), ("RG1", "GO:0007416", "synapse assembly"),
                        ("RG2", "GO:0072089", "stem cell proliferation"), ("RG2", "GO:0007416", "synapse assembly"),
                        ("RG2", "GO:0000077", "DNA damage checkpoint"), ("Ventral IPC", "GO:0006260", "DNA replication"),
                        ("Ventral IPC", "GO:0007416", "synapse assembly")]:
    le = go[(go.population == pop) & (go.pathway == term) & (go.arm == "Combined")].leadingEdge.iloc[0].split("/")
    x = w.loc[pop].reindex(le)
    sign = np.sign(x.Combined)
    out.append({"population": pop, "term": name, "leading_edge_genes": len(le),
                **{f"{p}_same_sign_pct": round(100 * (np.sign(x[p]) == sign).mean()) for p in pairs}})
o = pd.DataFrame(out); o.to_csv(data / "leading_edge_pair_agreement.tsv", sep="\t", index=False)
print(o.to_string(index=False))
