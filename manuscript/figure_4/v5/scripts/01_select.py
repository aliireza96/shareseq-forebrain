"""Prepare forebrain ATAC figure data and check the upstream estimates."""
from collections import Counter
import gzip
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parents[1]
ROOT = HERE.parents[2]
OUT = HERE / "data"
V1 = HERE.parent / "v1"
ANALYSES = ROOT / "study/intermediates"
PTW = ANALYSES / "ptw_fig23_redesign/tables"
ATAC = ANALYSES / "atac_manuscript_panels/tables"
STAGE = ROOT / "study/downstream/results"
POPS = ["RG1", "Dorsal IPC", "Cortical ExN", "RG2", "Ventral IPC",
        "MGE-CIN (Lhx6+)", "MGE-pallidal (Lhx8+)", "SPN"]
PANELS = dict(zip(POPS[:-1], ["4C", "4D", "4E", "S4G", "4F", "4G", "S4H"]))
GROUP = ["litter", "sex", "zygosity"]


def read(path):
    return pd.read_csv(path, sep="," if path.suffix == ".csv" else "\t",
                       float_precision="round_trip")


def save(table, filename):
    table.to_csv(OUT / filename, sep="\t", index=False, na_rep="NA")


def motifs():
    volcano = read(PTW / "A_allcell_volcano_746motifs.csv")
    ctcf = volcano.loc[volcano.TF == "CTCF"].squeeze()
    assert len(volcano) == volcano.motif.nunique() == 746
    assert ctcf["rank"] == 1 and ctcf.p == volcano.p.min() and ctcf.n_strata == 27
    assert round(ctcf.eff, 4) == -.0849 and f"{ctcf.p:.2e}" == "2.01e-04"
    save(volcano, "4A_volcano.tsv")
    print(f"4A: CTCF {ctcf.eff:.4f}, P {ctcf.p:.2e}, rank {ctcf['rank']}")

    candidates = read(PTW / "V_all_celltype_candidates.tsv").rename(
        columns={"cell_type": "population", "gene": "TF_gene"})
    assert len(candidates) == 99 and not candidates.duplicated(["population", "motif"]).any()
    assert set(candidates.population) == set(PANELS)
    assert candidates.FDR.lt(.10).all() and candidates.effect_screen.ne(0).all()
    candidates = candidates[["population", "motif", "TF_gene", "effect_screen", "FDR"]].copy()
    candidates["population"] = pd.Categorical(candidates.population, POPS, ordered=True)
    candidates = candidates.sort_values(["population", "effect_screen", "motif"])
    candidates["screen"] = np.where(candidates.population == POPS[6],
                                    "MGE-pallidal extension", "Historical")
    historical = read(V1 / "data/Table_S4_candidates.tsv")
    check = candidates.merge(historical[["population", "motif", "tier"]],
                             on=["population", "motif"], validate="one_to_one")
    assert len(check) == 99 and check.screen.eq(check.tier).all()
    assert candidates.screen.eq("Historical").sum() == 92
    save(candidates, "Table_S4_candidates.tsv")

    counts, selected = [], []
    for pop in POPS:
        group = candidates[candidates.population == pop]
        # Sort by effect within sign. The motif name breaks any exact effect ties.
        low = group[group.effect_screen < 0].sort_values(["effect_screen", "motif"])
        high = group[group.effect_screen > 0].sort_values(
            ["effect_screen", "motif"], ascending=[False, True])
        counts.append((pop, len(low), len(high)))
        if pop in PANELS:
            pick = pd.concat([high.head(5), low.head(5)]).sort_values(
                ["effect_screen", "motif"], ascending=[False, True])
            selected.append(pick.assign(panel=PANELS[pop]))
            print(f"{PANELS[pop]} {pop}: {', '.join(pick.motif)}")
    selected = pd.concat(selected, ignore_index=True)
    assert "LHX6" in set(selected.loc[selected.panel == "4G", "motif"])
    counts = pd.DataFrame(counts, columns=["population", "lower", "higher"])
    assert counts[["lower", "higher"]].to_numpy().sum() == 99
    assert tuple(counts.iloc[-1, 1:]) == (0, 0)
    print(counts.to_string(index=False))
    save(counts, "4B_counts.tsv")
    save(selected[["panel", "population", "motif", "effect_screen"]], "selected_motifs.tsv")


def qc():
    summary = read(V1 / "data/S4A_embryo_QC.tsv")
    published = read(ATAC / "05_atac_qc_real_metrics.csv")
    comparable = summary[summary.litter == "A"].merge(published, on=["sex", "zygosity", "n"],
                                                       validate="one_to_one")
    assert len(comparable) == 4
    np.testing.assert_allclose(comparable.TSS, comparable.median_TSS, atol=.0051)
    np.testing.assert_allclose(comparable.FRiP, comparable.median_FRiP, atol=.051)

    a = read(STAGE / "tables/09b_atac_qc_per_cell.tsv.gz").rename(
        columns={"TSS.enrichment": "TSS", "pct_reads_in_peaks": "FRiP"})
    md = read(V1 / ".work/multirun.tsv")
    b = md.loc[md.run == "prev1"].merge(read(V1 / ".work/B_tss.tsv"), on="cell",
                                       validate="one_to_one").rename(columns={"tss": "TSS"})
    # Each deduplicated BED record counts once, regardless of its read support.
    paths = [STAGE / "atac/fragments/09_relaxed_run2_all_rna.fragments.tsv.gz",
             ROOT / "clean_fastq_files/ATAC_fragments/merged/ATAC_merged.fragments.bed.gz"]
    for table, litter, path in zip([a, b], ["A", "B"], paths):
        counts = Counter()
        with gzip.open(path, "rb") as source:
            for line in source:
                counts[line.split(b"\t", 4)[3]] += 1
        barcodes = table.cell
        if litter == "B":
            barcodes = barcodes.str.split("_", n=1).str[1].str.replace("+", ",", regex=False) + ",P1.01"
        table["fragments"] = [counts[key.encode()] for key in barcodes]
        table["litter"] = litter
    b["FRiP"] = 100 * b.peak_frag / b.fragments.replace(0, np.nan)
    fields = ["cell", *GROUP, "fragments", "TSS", "FRiP"]
    nuclei = pd.concat([a[fields], b[fields]], ignore_index=True)
    assert nuclei.cell.is_unique and nuclei[fields].notna().all().all()
    grouped = nuclei.groupby(GROUP)
    reference = summary.set_index(GROUP).sort_index()
    pd.testing.assert_index_equal(grouped.size().index, reference.index)
    np.testing.assert_array_equal(grouped.size(), reference.n)
    np.testing.assert_allclose(grouped[fields[-3:]].median(), reference[fields[-3:]], atol=1e-8)
    save(nuclei, "S4ABC_nucleus_QC.tsv.gz")
    save(summary, "S4ABC_embryo_QC.tsv")
    save(read(V1 / "data/S4A_fragment_profile.tsv"), "S4D_fragment_profile.tsv")
    print(f"S4A to S4C: {len(nuclei)} nuclei; all 24 embryo medians match v1.")
    print(nuclei[fields[-3:]].describe().to_string())


def forests():
    forest = read(V1 / "data/4B_ctcf_forest.tsv")
    recon = read(V1 / "data/ctcf_reconciliation.tsv")
    ref = recon[(recon.scope == "Dorsal_excitatory") & (recon.background == "Saved A+B+C")]
    combined = ref[(ref.estimator == "A+B within-litter Stouffer") & (ref.arm == "All")].squeeze()
    forest["BH_FDR"] = np.where(forest.label == "Combined", combined.BH_FDR, np.nan)
    assert np.isclose(forest.loc[forest.label == "Combined", "effect"].item(), combined.effect)
    arms = read(ATAC / "01_ctcf_per_litter_arms.csv")
    arms = arms[(arms.lineage == "Dorsal_excitatory") & arms.lens.isin(["Female", "Male"])].copy()
    arms["label"] = arms.litter.str[0] + " " + arms.lens.str.lower()
    forest = forest.merge(arms[["label", "eff", "lo", "hi"]], how="left", on="label",
                          validate="one_to_one")
    pairs = forest[forest.eff.notna()]
    assert len(pairs) == 4 and np.allclose(pairs.effect, pairs.eff)
    assert forest.effect.round(3).tolist() == [-.111, -.009, -.241, -.152, -.141, -.109]
    save(forest.drop(columns="eff"), "S4E_dorsal_CTCF.tsv")
    ct = read(PTW / "A_allcell_by_celltype.tsv").rename(columns={"celltype": "population"})
    ct = ct.loc[ct.population != "Cajal-Retzius"].set_index("population").reindex(POPS)
    ct["n_strata"] = ct.n_strata.astype("Int64")
    ct["lo"] = ct.eff - 1.96 * ct.se
    ct["hi"] = ct.eff + 1.96 * ct.se
    assert list(ct.index[ct.eff.isna()]) == ["MGE-pallidal (Lhx8+)"]
    save(ct[["n_strata", "eff", "se", "lo", "hi"]].reset_index(), "S4F_population_CTCF.tsv")


if __name__ == "__main__":
    OUT.mkdir(exist_ok=True)
    motifs()
    qc()
    forests()
