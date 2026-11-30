"""Select Figure 3 and S3 rows from the four-pair results.

With --v3, extend the saved v2 selections with neuron pathway and driver rows.
The default rebuilds v2. See README_v3.md for the display rules.
"""
import argparse
import re
from pathlib import Path
import numpy as np
import pandas as pd

here = Path(__file__).resolve().parents[1]
fig3 = here.parent
four = fig3 / "enrichment/nucleus_sensitivity/two_litter/data"
litA = fig3 / "enrichment/nucleus_sensitivity/data"
survey = fig3 / "panel_design/survey"
cc_dir = fig3 / "downstream/results/telencephalic_only/supporting_analyses/proliferation_stress_two_litter/tables"
out = here / "data"
POPS = ["RG1", "RG2", "Dorsal IPC", "Ventral IPC", "Cortical ExN", "SPN", "MGE-CIN (Lhx6+)", "MGE-pallidal (Lhx8+)", "Cajal-Retzius"]
PAIRS = ["A_Run2|Female", "A_Run2|Male", "B_prevRep1|Female", "B_prevRep1|Male"]
SPILL = re.compile(r"hair|molting|keratinocyte|epiderm|chondrocyte|osteoblast|lung|respiratory|kidney|renal|nephron|"
                   r"immunoglobulin|immune receptor|cardiac|heart|muscle|bone|ossification|tooth|odontogenesis|mammary|"
                   r"skin|limb|digestive|gonad|sperm|oocyte|placenta|T cell|B cell|leukocyte|lymphocyte|myeloid|erythro|"
                   r"hepat|liver|connective tissue|pancrea|gland", re.I)
names = pd.read_csv(survey / "go_names.tsv", sep="\t").drop_duplicates("pathway").set_index("pathway").term

def select_v3():
    v3 = out / "v3"
    v3.mkdir(exist_ok=True)
    neurons = ["Cortical ExN", "SPN", "MGE-CIN (Lhx6+)", "MGE-pallidal (Lhx8+)"]
    progenitors = ["RG1", "RG2", "Dorsal IPC", "Ventral IPC"]
    go = pd.read_csv(four / "nucleus_GO.tsv.gz", sep="\t")
    combined = go[go.arm.eq("Combined") & go.population.isin(neurons)].copy()
    combined["term"] = combined.pathway.map(names)
    assert not combined.term.isna().any()
    genes = pd.read_csv(out / "Table_S3_gene_hits.tsv", sep="\t")
    eligible = genes[genes.clean & genes.pairs_same_sign.ge(3) & genes.gene.ne("Tacc1")]
    eligible = eligible.set_index(["population", "gene"]).Combined.to_dict()
    exn = pd.read_csv(out / "S3C_cortical_ExN_terms.tsv", sep="\t").head(3)
    choices = []
    for pop in neurons:
        candidates = combined[combined.population.eq(pop)].copy()
        candidates["linked"] = [
            [g for g in r.leadingEdge.split("/") if eligible.get((pop, g), 0)*r.NES > 0]
            for r in candidates.itertuples()
        ]
        if pop == neurons[0]:
            selected = candidates.set_index("pathway").loc[exn.pathway].reset_index()
        else:
            # No corrected hits in these populations. Prefer terms with two
            # qualifying drivers, then one, then zero; rank within tier by |NES|.
            assert candidates.padj.min() >= .05
            candidates = candidates[candidates.pval.lt(.05) & ~candidates.term.str.contains(SPILL)
                                    & ~candidates.term.str.contains("epithel",case=False)].copy()
            selected = candidates.assign(driver_tier=candidates.linked.str.len().clip(upper=2),
                                         abs_NES=candidates.NES.abs()).sort_values(
                ["driver_tier","abs_NES","pval","pathway"],ascending=[False,False,True,True]).head(1)
        choices.extend(selected.to_dict("records"))
    selected = pd.DataFrame(choices)
    selected["evidence"] = np.where(selected.padj.lt(.05), "FDR < 0.05", "Nominal only")
    selected["eligible_genes"] = selected.linked.str.join("/")
    selected[["population","pathway","term","NES","pval","padj","evidence","eligible_genes"]].to_csv(
        v3 / "3C_neuron_pathways.tsv",sep="\t",index=False)
    grid = combined[combined.pathway.isin(selected.pathway)]
    grid[["population","pathway","term","NES","pval","padj"]].to_csv(v3 / "3C_grid.tsv",sep="\t",index=False)

    drivers = pd.read_csv(out/"3C_drivers.tsv",sep="\t")[["gene","term","population"]]
    drivers["block"] = "Progenitors"
    links = drivers.to_dict("records")
    plotted = set(drivers.gene)
    for row in selected.itertuples():
        if row.linked:
            # Avoid repeating a gene when another qualified example is available.
            gene = min(row.linked,key=lambda g:(g in plotted,-abs(eligible[row.population,g]),g))
            links.append(dict(gene=gene,term=row.term,population=row.population,block="Neurons"))
            plotted.add(gene)
    drivers = pd.DataFrame(links)
    drivers.to_csv(v3 / "3D_driver_links.tsv",sep="\t",index=False)
    g = pd.read_csv(four/"nucleus_gene_ranks.tsv.gz",sep="\t")
    g = g[g.arm.eq("Combined") & g.population.isin(progenitors+neurons) & g.gene.isin(plotted)]
    g[["population","gene","auc_minus_half","nucleus_gene_BH"]].to_csv(v3/"3D_effects.tsv",sep="\t",index=False)
    sex = pd.read_csv(out/"S3A_sex_nes.tsv",sep="\t").query("padj_Combined < .05").copy()
    sex["same_direction"] = sex.NES_Female*sex.NES_Male>0
    assert not sex.duplicated(["population","pathway"]).any()
    sex.to_csv(v3/"S3A_points.tsv",sep="\t",index=False)
    print(selected[["population","term","pval","padj","eligible_genes"]].to_string(index=False))
    print(sex.groupby("population").same_direction.agg(["sum","size"]))

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--v3",action="store_true",help="write version 3 display tables")
if parser.parse_args().v3:
    select_v3()
    raise SystemExit

go = pd.read_csv(four / "nucleus_GO.tsv.gz", sep="\t")
comb = go[go.arm == "Combined"].copy()
comb["term"] = comb.pathway.map(names)
hits = comb[(comb.padj < 0.05) & ~comb.term.fillna("").str.contains(SPILL)].copy()
chosen = []
for (pop, sgn), x in hits.groupby(["population", np.sign(hits.NES)]):
    kept = []
    for _, r in x.reindex(x.NES.abs().sort_values(ascending=False).index).iterrows():
        le = set(r.leadingEdge.split("/"))
        if all(len(le & k) / len(le | k) < 0.25 for _, k in kept):
            kept.append((r, le))
        if len(kept) == 3:
            break
    chosen += [r for r, _ in kept]
cand = pd.DataFrame(chosen)
cand["max_abs"] = cand.groupby("pathway").NES.transform(lambda v: v.abs().max())
cand = cand.sort_values("max_abs", ascending=False).drop_duplicates("pathway")
# full GO gene sets for the cross-population collapse
import subprocess, json  # noqa: E401
gs_file = out / "go_sets_selected.json"
ids = list(cand.pathway)
r_code = f"""suppressMessages(library(org.Mm.eg.db)); ids <- c({",".join(repr(i) for i in ids)})
x <- AnnotationDbi::select(org.Mm.eg.db, keys=ids, keytype='GOALL', columns='SYMBOL')
cat(jsonlite::toJSON(split(unique(x[,c('GOALL','SYMBOL')])$SYMBOL, unique(x[,c('GOALL','SYMBOL')])$GOALL)))"""
sets = json.loads(subprocess.run(["Rscript", "-e", r_code], capture_output=True, text=True, check=True).stdout)
rows = []
for _, r in cand.iterrows():
    s = set(sets[r.pathway])
    if all(not (np.sign(k.NES) == np.sign(r.NES) and len(s & set(sets[k.pathway])) / len(s | set(sets[k.pathway])) >= 0.5) for k in rows):
        rows.append(r)
rows = pd.DataFrame(rows)
rows["direction"] = np.where(rows.NES > 0, "higher_in_Het", "lower_in_Het")
rows["source_population"] = rows.population
order = {p: i for i, p in enumerate(POPS)}
rows = rows.assign(o=rows.population.map(order), d=(rows.direction == "lower_in_Het").astype(int)).sort_values(["d", "o", "NES"], ascending=[True, True, False])
row_ids = list(rows.pathway)
grid = comb[comb.pathway.isin(row_ids)][["population", "pathway", "term", "NES", "padj", "size"]]
grid.to_csv(out / "3A_pathway_grid.tsv", sep="\t", index=False)
rows[["pathway", "term", "direction", "source_population", "NES", "padj"]].to_csv(out / "3A_rows.tsv", sep="\t", index=False)
# Column annotation: all combined pathway hits (before the spillover filter), as reported in the README.
counts = comb[comb.padj < 0.05].groupby("population").size().reindex(POPS, fill_value=0).rename("pathway_hits")
counts.to_csv(out / "3A_hit_counts.tsv", sep="\t")

# Gene universe for the gene panels (revised 2026-11-24 after review)
flag = pd.read_csv(survey / "four_pairs/gene_hits_flagged.tsv.gz", sep="\t")
g = pd.read_csv(four / "nucleus_gene_ranks.tsv.gz", sep="\t")
pe = g[g.arm.isin(PAIRS + ["Combined"])].pivot_table(index=["population", "gene"], columns="arm", values="auc_minus_half")
flag = flag.merge(pe.reset_index(), on=["population", "gene"])
flag["pairs_same_sign"] = sum((np.sign(flag[p]) == np.sign(flag.Combined)).astype(int) for p in PAIRS)
# Supplementary table: every gene hit per cell type with its flags and per-pair effects.
tab = flag.assign(o=flag.population.map(order)).sort_values(["o", "direction", "Combined"])
tab[["population", "direction", "gene", "Combined", "nucleus_gene_BH_Combined"] + PAIRS +
    ["pairs_same_sign", "cross_lineage", "single_pair", "clean"]].to_csv(out / "Table_S3_gene_hits.tsv", sep="\t", index=False)
print("gene hits", len(tab), "| clean", int(tab.clean.sum()), "| clean and same sign in >= 3 pairs",
      int((tab.clean & (tab.pairs_same_sign >= 3)).sum()), "| in all 4", int((tab.clean & (tab.pairs_same_sign == 4)).sum()))

# 3C: genes that drive the 3A/3B programs. For each progenitor term, its leading-edge genes in the
# population where it was selected; keep clean gene hits there, same sign as the term, same sign
# in at least three of four embryo pairs, Tacc1 excluded. Rank by the number of selected terms the
# gene leads, then |effect|; 8 per direction. Each gene is labelled with the strongest term it leads.
PROG4 = ["RG1", "RG2", "Dorsal IPC", "Ventral IPC"]
prog_rows = rows[rows.source_population.isin(["RG1", "RG2", "Ventral IPC"])]
lead = []
for _, r in prog_rows.iterrows():
    le_ = comb[(comb.population == r.source_population) & (comb.pathway == r.pathway)].leadingEdge.iloc[0].split("/")
    lead += [(gene, r.source_population, r.pathway, r.term, r.NES, r.direction) for gene in le_]
lead = pd.DataFrame(lead, columns=["gene", "population", "pathway", "term", "term_NES", "direction"])
ok = flag[flag.clean & (flag.gene != "Tacc1") & (flag.pairs_same_sign >= 3)][["population", "gene", "direction", "Combined"]]
lead = lead.merge(ok, on=["population", "gene", "direction"])
score = lead.groupby(["gene", "direction"]).agg(terms_led=("pathway", "nunique"), max_effect=("Combined", lambda v: v.abs().max())).reset_index()
label = lead.loc[lead.groupby(["gene", "direction"]).term_NES.apply(lambda v: v.abs().idxmax())][["gene", "direction", "term", "population"]]
drivers = score.merge(label, on=["gene", "direction"]).sort_values(["direction", "terms_led", "max_effect"], ascending=[True, False, False])
drivers = drivers.groupby("direction").head(8)
eff = g[(g.arm == "Combined") & g.population.isin(PROG4) & g.gene.isin(drivers.gene)][["population", "gene", "auc_minus_half", "nucleus_gene_BH"]]
drivers.to_csv(out / "3C_drivers.tsv", sep="\t", index=False)
eff.to_csv(out / "3C_driver_effects.tsv", sep="\t", index=False)
print(drivers.to_string(index=False))

# S3B: what carries "stem cell proliferation" in RG1, compared with the cell-cycle genes used for
# the S-phase and G2/M scores (curated panels in reanalyze_AB_two_litter_proliferation_stress.R).
S_GENES = ["Mcm2", "Mcm3", "Mcm4", "Mcm5", "Mcm6", "Mcm7", "Pcna", "Rrm1", "Rrm2", "Tyms", "Cdc6", "Cdc45", "Gins2", "Slbp",
           "Cdca7", "Hells", "Uhrf1", "Dhfr", "Fen1", "Gmnn", "Clspn", "Chaf1b", "Wdr76", "Ung", "E2f1"]
G2M_GENES = ["Mki67", "Top2a", "Ccnb1", "Ccnb2", "Cdk1", "Cks2", "Bub1", "Bub1b", "Aurka", "Aurkb", "Birc5", "Cenpa", "Cenpe",
             "Cenpf", "Plk1", "Cdc20", "Ttk", "Kif11", "Kif23", "Kif2c", "Hmgb2", "Tpx2", "Ube2c", "Nusap1", "Anln", "Cdca3",
             "Cdca8", "Ndc80", "Ckap2", "Tacc3", "Gtse1", "Ect2", "Hmmr"]
term = comb[(comb.population == "RG1") & (comb.pathway == "GO:0072089")].iloc[0]
rg1 = g[(g.population == "RG1") & (g.arm == "Combined")].set_index("gene")
groups = [("Stem cell proliferation\nleading edge", term.leadingEdge.split("/")), ("S-phase genes", S_GENES), ("G2/M genes", G2M_GENES)]
s3b = pd.concat([rg1.reindex(gs).dropna(subset=["auc_minus_half"]).assign(group=name).reset_index()[["group", "gene", "auc_minus_half", "nucleus_gene_BH"]]
                 for name, gs in groups])
s3b.to_csv(out / "S3B_gene_groups.tsv", sep="\t", index=False)
print(s3b.groupby("group").auc_minus_half.agg(["size", "median"]).round(3))

# S3C: cortical ExN pathway hits, redundancy-collapsed as for 3A
cx = hits[hits.population == "Cortical ExN"].copy()
keep_cx = []
for _, r in cx.reindex(cx.NES.abs().sort_values(ascending=False).index).iterrows():
    le_ = set(r.leadingEdge.split("/"))
    if all(len(le_ & k) / len(le_ | k) < 0.25 for _, k in keep_cx):
        keep_cx.append((r, le_))
pd.DataFrame([r for r, _ in keep_cx])[["population", "pathway", "term", "NES", "padj", "size"]].to_csv(out / "S3C_cortical_ExN_terms.tsv", sep="\t", index=False)

# S3A
nes = go.pivot_table(index=["population", "pathway"], columns="arm", values=["NES", "padj"])
nes.columns = [f"{a}_{b}" for a, b in nes.columns]
nes = nes.reset_index()
nes = nes[nes.population.isin(["RG1", "RG2", "Ventral IPC", "Cortical ExN"])]
nes[["population", "pathway", "NES_Female", "NES_Male", "NES_Combined", "padj_Combined"]].to_csv(out / "S3A_sex_nes.tsv", sep="\t", index=False)
agree = pd.read_csv(four / "sex_agreement.tsv", sep="\t")
agree.to_csv(out / "S3A_sex_agreement.tsv", sep="\t", index=False)

# S3B cell-cycle measures (two-litter proliferation analysis)
cc = pd.read_csv(cc_dir / "two_litter_per_litter_sex_deltas.tsv", sep="\t")
cc = cc[cc.umap_label.isin(["RG1", "RG2"]) & cc.metric.isin(["cycling_fraction", "S_score", "G2M_score"])]
cc.to_csv(out / "S3B_cell_cycle_pairs.tsv", sep="\t", index=False)
mod = pd.read_csv(cc_dir / "two_litter_sample_unit_model_results.tsv", sep="\t")
mod = mod[mod.umap_label.isin(["RG1", "RG2"]) & mod.metric.isin(["cycling_fraction", "S_score", "G2M_score"]) & (mod.model_id == "common_effect")]
mod.to_csv(out / "S3B_cell_cycle_model.tsv", sep="\t", index=False)
std = pd.read_csv(cc_dir / "two_litter_standardized_effects_with_intervals.tsv", sep="\t")
std = std[std.umap_label.isin(["RG1", "RG2"]) & std.metric_label.isin(["Cycling fraction", "S-phase module score", "G2M module score"])]
std.to_csv(out / "S3B_cell_cycle_standardized.tsv", sep="\t", index=False)

pd.set_option("display.width", 220, "display.max_rows", 100)
print(rows[["term", "direction", "source_population", "NES", "padj"]].round(3).to_string(index=False))
print(counts.to_string())
print(mod[["umap_label", "metric", "estimate", "BH_FDR_global20"]].round(4).to_string(index=False))
