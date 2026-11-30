"""Draw the approved Figure 3 and S3 pages and export individual panels."""
from pathlib import Path
from functools import partial
import sys
import numpy as np
import pandas as pd
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle


here = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(here.parent / "figure_2" / "scripts"))
from print_layout import render

D = here / "data"
mpl.rcParams.update({"font.family": "Arial", "font.size": 8, "pdf.fonttype": 42, "svg.fonttype": "none", "axes.linewidth": .6})
TEAL, BROWN, INK, GREY, MUTED = "#01665E", "#8C510A", "#323232", "#cbcbcb", "#5a5a5a"
CM = LinearSegmentedColormap.from_list("conference", [TEAL, "white", BROWN])
NORM = Normalize(-2.5, 2.5)
GNORM = Normalize(-.12, .12)
PROG = ["RG1", "RG2", "Ventral IPC"]
PROG4 = ["RG1", "RG2", "Dorsal IPC", "Ventral IPC"]


NEURONS = ["Cortical ExN", "SPN", "MGE-CIN (Lhx6+)", "MGE-pallidal (Lhx8+)"]
EFFECT_COLORS = LinearSegmentedColormap.from_list("signed_effect",[TEAL,"#c9cfcb",BROWN])

def cap(t):
    return t[:1].upper() + t[1:]

def wrap(t, n=38):
    words, lines, cur = t.split(), [], ""
    for w in words:
        if len(cur) + len(w) + 1 > n and cur:
            lines.append(cur); cur = w
        else:
            cur = f"{cur} {w}".strip()
    return "\n".join(lines + [cur])

def clean_axes(ax):
    for s in ["top", "right", "left", "bottom"]:
        ax.spines[s].set_visible(False)
    ax.tick_params(length=0)

def xlabels(cols):
    return [c.replace("Ventral IPC", "Ventral\nIPC").replace("Dorsal IPC", "Dorsal\nIPC") for c in cols]

def sex_scatter(ax,sex):
    lim=np.ceil(sex[["NES_Female","NES_Male"]].abs().max().max()*2)/2
    for xy in [(0,0),(-lim,-lim)]:
        ax.add_patch(Rectangle(xy,lim,lim,color="#eef3ef",lw=0,zorder=0))
    for high,col,mark in [(False,TEAL,"o"),(True,BROWN,"^")]:
        group=sex[sex.NES_Combined.gt(0)==high]
        ax.scatter(group.NES_Female,group.NES_Male,s=8,color=col,marker=mark,alpha=.75,lw=0,zorder=2)
    ax.axhline(0,lw=.65,color="#8f968f");ax.axvline(0,lw=.65,color="#8f968f")
    ax.set(xlim=(-lim,lim),ylim=(-lim,lim),aspect="equal",xticks=[-2,0,2],yticks=[-2,0,2],xlabel="Female NES",ylabel="Male NES")
    ax.spines[["top","right"]].set_visible(False);ax.tick_params(length=3)

def evidence_point(ax,x,y,value,q,norm,p=None,area=29):
    color = EFFECT_COLORS(norm(value))
    if q < .05:
        ax.scatter(x,y,s=area,marker="o",facecolors=color,edgecolors=INK,linewidths=.65,zorder=3)
    elif p is not None and p < .05:
        ax.scatter(x,y,s=.84*area,marker="D",facecolors=color,edgecolors=INK,linewidths=.65,zorder=3)
    else:
        ax.scatter(x,y,s=.63*area,marker="o",facecolors="white",edgecolors=[color],linewidths=1.0,zorder=3)

def evidence_key(box, x, y, nominal):
    entries = [("o", INK, INK, "Significant\nFDR < 0.05" if nominal else "Significant (FDR < 0.05)")]
    if nominal:
        entries.append(("D", "#999999", INK, "Nominal only\nP < 0.05, FDR ≥ 0.05"))
    entries.extend([("o", "white", "#777777", "Not significant\nP ≥ 0.05" if nominal else "Not significant"),
                    ("x", "none", "#979797", "Not tested")])
    handles = [Line2D([], [], marker=k, ms=4.5, mfc=fill, mec=edge, mew=.85, ls="", label=lab)
               for k, fill, edge, lab in entries]
    box.legend(x, y, handles=handles, ncol=len(entries), fontsize=6.3,
               handletextpad=.25, columnspacing=.9, handlelength=1)


def effect_scale(box, y, norm, ticks, labels, title):
    cax = box.axes(14, y, 40, 1.8)
    bar = mpl.colorbar.ColorbarBase(cax, cmap=EFFECT_COLORS, norm=norm, orientation="horizontal")
    bar.set_ticks(ticks, labels=labels)
    bar.outline.set_visible(False)
    cax.tick_params(labelsize=6, length=2, pad=1)
    cax.set_title(title, fontsize=6.5, loc="left", pad=2)


def matrix_rows(ax,rows,grid,populations,labels,wrap_at):
    for i,row in enumerate(rows.itertuples()):
        for j,pop in enumerate(populations):
            if (row.pathway,pop) in grid.index:
                test=grid.loc[(row.pathway,pop)]
                evidence_point(ax,j,i,test.NES,test.padj,NORM,test.pval)
            else:
                ax.scatter(j,i,s=8,marker="x",color="#979797",lw=.85,zorder=3)
    ax.set(xticks=range(len(labels)),yticks=range(len(rows)),xlim=(-.5,len(labels)-.5),ylim=(len(rows)-.5,-.5))
    ax.set_xticklabels(labels,fontsize=6.5)
    ax.set_yticklabels([wrap(cap(t),wrap_at) for t in rows.term],fontsize=6.4)
    clean_axes(ax)
    ax.tick_params(pad=2)
    ax.set_axisbelow(True)
    ax.grid(axis="y",lw=.5,color="#e6e8e6")

# Aligned physical columns for both full-width matrices, measured within the panel.
MATRIX_X = 25
PITCH = 14
MATRIX_WIDTH = 4 * PITCH
PATHWAY_X = MATRIX_X + MATRIX_WIDTH + 2


def progenitor_matrix(box, rows, grid, direction):
    group = rows[rows.direction.eq(direction) & rows.source_population.isin(PROG)]
    higher = direction == "higher_in_Het"
    box.text(45 + 1.5*PITCH, 0.5, "Higher in Ctcf het" if higher else "Lower in Ctcf het",
             ha="center", va="top", fontsize=7, color=BROWN if higher else TEAL)
    ax = box.axes(45, 6.5, 3*PITCH, 33)
    matrix_rows(ax, group, grid, PROG, xlabels(PROG), 36)


def neuron_matrix(box, grid):
    rows = pd.read_csv(D / "3C_neuron_pathways.tsv", sep="\t")
    box.text(PATHWAY_X, 0.3, "Lower in Ctcf het",
             ha="left", va="top", fontsize=7, color=TEAL)
    box.text(PATHWAY_X + 26, 0.3, "Higher in Ctcf het",
             ha="left", va="top", fontsize=7, color=BROWN)
    ax = box.axes(MATRIX_X, 4.7, MATRIX_WIDTH, 25)
    matrix_rows(ax, rows, grid, NEURONS,
                ["Cortical\nExN", "SPN", "MGE-CIN\n(Lhx6+)", "MGE-pallidal\n(Lhx8+)"], 80)
    ax.yaxis.tick_right()
    ax.tick_params(axis="y", pad=(PATHWAY_X-MATRIX_X-MATRIX_WIDTH)*72/25.4)
    ax.axhline(2.5, color="#b4bab4", lw=.65)
    effect_scale(box, 40.8, NORM, [-2, 0, 2], ["−2", "0", "+2"], "Normalized enrichment score")
    evidence_key(box, 118, 41, True)


def driver_matrix(box):
    drivers = pd.read_csv(D / "3D_driver_links.tsv", sep="\t")
    effects = pd.read_csv(D / "3D_effects.tsv", sep="\t").set_index(["gene", "population"], verify_integrity=True)
    ax = box.axes(MATRIX_X, 6, MATRIX_WIDTH, 69)
    probability_norm = Normalize(37, 63)
    label_x = (PATHWAY_X-MATRIX_X)/MATRIX_WIDTH
    for i, row in enumerate(drivers.itertuples()):
        for j, pop in enumerate(PROG4+NEURONS):
            if (row.gene, pop) not in effects.index:
                ax.scatter(j, i, s=7, marker="x", color="#979797", lw=.7)
                continue
            r = effects.loc[(row.gene, pop)]
            evidence_point(ax, j, i, 100*(.5+r.auc_minus_half), r.nucleus_gene_BH,
                           probability_norm, area=22)
        ax.text(label_x, i, cap(row.term), transform=ax.get_yaxis_transform(), va="center", fontsize=6.4)
    box.text(PATHWAY_X, 3, "Leading-edge pathway", fontsize=6.5, weight="bold", va="center")
    for frac, label in [(.25, "Progenitors"), (.75, "Neurons")]:
        box.text(MATRIX_X+MATRIX_WIDTH*frac, 3, label, ha="center", va="center", fontsize=6.5, weight="bold")
    ax.set(xticks=range(8), yticks=range(len(drivers)), xlim=(-.5, 7.5), ylim=(len(drivers)-.5, -.5))
    ax.set_xticklabels(["RG1", "RG2", "Dorsal IPC", "Ventral IPC", "Cortical ExN", "SPN", "MGE-CIN", "MGE-pallidal"], fontsize=6)
    ax.tick_params(axis="x", labelrotation=47)
    for tick in ax.get_xticklabels():
        tick.set_ha("right")
        tick.set_rotation_mode("anchor")
    ax.set_yticklabels(drivers.gene, style="italic", fontsize=6.4)
    clean_axes(ax)
    ax.tick_params(pad=2)
    ax.set_axisbelow(True)
    ax.grid(axis="y", lw=.5, color="#e6e8e6")
    ax.axvline(3.5, color="#999999", lw=.65)
    ax.axhline(drivers.block.eq("Progenitors").sum()-.5, color="#999999", lw=.65)
    effect_scale(box, 89, probability_norm, [37, 50, 63], ["37%", "50%", "63%"],
                 "Probability Het expression ranks higher")
    evidence_key(box, 119, 89, False)


def by_sex(box):
    ax = box.axes(25, 9, 41, 41)
    sex = pd.read_csv(D / "S3A_points.tsv", sep="\t")
    sex_scatter(ax, sex)
    ax.tick_params(pad=2)
    handles = [Line2D([], [], marker=m, ls="", ms=4, mfc=c, mec="none", label=t)
               for m, c, t in [("o", TEAL, "Lower in Het"), ("^", BROWN, "Higher in Het")]]
    box.legend(45.5, 5.5, handles=handles, ncol=2, columnspacing=1, handlelength=1, handletextpad=.3)


def gene_groups(box):
    g = pd.read_csv(D / "S3B_gene_groups.tsv", sep="\t")
    ax = box.axes(34, 9, 52, 41)
    rng = np.random.default_rng(1)
    group_labels = []
    for i, (name, group) in enumerate(g.groupby("group", sort=False)):
        score = 100*(.5+group.auc_minus_half)
        ax.scatter(score, i+rng.uniform(-.17, .17, len(group)), s=12, color=BROWN if i == 0 else "#7d8780", lw=0, alpha=.8)
        ax.vlines(score.median(), i-.26, i+.26, color=INK, lw=1.3)
        group_labels.append(f"{name}\n(n = {len(group)}, median {score.median():.1f}%)")
    lead = g[g.group.eq(g.group.iloc[0])].nlargest(5, "auc_minus_half")
    box.text(6, 4.3, "Leading edge: "+", ".join(lead.gene), fontsize=6.4, va="center", style="italic", color=BROWN)
    ax.set(yticks=[0, 1, 2], yticklabels=group_labels, xlim=(47, 56.5), ylim=(2.55, -.57), xticks=[48, 50, 52, 54, 56])
    ax.xaxis.set_major_formatter(mpl.ticker.PercentFormatter(xmax=100, decimals=0))
    ax.axvline(50, lw=.7, ls=":", color="#888888", zorder=0)
    ax.tick_params(axis="y", labelsize=6.3, length=0, pad=2)
    ax.tick_params(axis="x", length=3, pad=2)
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.set_xlabel("Probability Het expression ranks higher")
    median = Line2D([], [], ls="", marker="|", ms=6, mew=1.3, color=INK, label="Median")
    box.legend(78, 5, handles=[median], handlelength=.7, handletextpad=.3)


def radial_glia(box):
    st = pd.read_csv(D / "S3C_cell_cycle_standardized.tsv", sep="\t")
    metrics = ["Cycling fraction", "S-phase module score", "G2M module score"]
    ax = box.axes(25, 2, 152, 25)
    handles = []
    for pop, offset, color, mark in [("RG1", -.13, TEAL, "o"), ("RG2", .13, BROWN, "s")]:
        data = st[st.umap_label.eq(pop)].set_index("metric_label").loc[metrics]
        y = np.arange(3)+offset
        ax.hlines(y, data.lo, data.hi, color=color, lw=1.1)
        handles.append(ax.scatter(data.est, y, s=17, marker=mark, color=color, label=pop, zorder=3))
    ax.axvline(0, color="#7a817b", ls=":", lw=.8)
    ax.set(xlim=(-3.2, 3.2), ylim=(2.43, -.43), yticks=range(3),
           yticklabels=["Cycling fraction", "S-phase score", "G2/M score"], xticks=range(-3, 4))
    ax.set_xlabel("Standardized Het − control difference (95% CI)")
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.tick_params(axis="y", length=0, pad=2)
    ax.tick_params(axis="x", length=3, pad=2)
    ax.legend(handles=handles, loc="center left", bbox_to_anchor=(.847, .5), frameon=False,
              handlelength=1, handletextpad=.4, borderaxespad=.4)


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--panels-only", action="store_true")
    args = parser.parse_args()
    rows = pd.read_csv(D / "3A_rows.tsv", sep="\t")
    scores = pd.read_csv(D / "3ABC_pathway_scores.tsv", sep="\t")
    grid = scores.set_index(["pathway", "population"], verify_integrity=True)
    ext = ("pdf", "svg", "png")
    render(here, "Figure_3", 200, [
        ("A", "3A", (2, 2, 88, 48), partial(progenitor_matrix, rows=rows, grid=grid, direction="higher_in_Het")),
        ("B", "3B", (93, 2, 88, 48), partial(progenitor_matrix, rows=rows, grid=grid, direction="lower_in_Het")),
        ("C", "3C", (2, 53, 179, 47), partial(neuron_matrix, grid=grid)),
        ("D", "3D", (2, 103, 179, 95), driver_matrix),
    ], ext, args.panels_only)
    render(here, "Figure_S3", 106, [
        ("A", "S3A", (2, 2, 88, 61), by_sex),
        ("B", "S3B", (93, 2, 88, 61), gene_groups),
        ("C", "S3C", (2, 66, 179, 38), radial_glia),
    ], ext, args.panels_only)
