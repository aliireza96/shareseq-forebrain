"""Draw individual vector panels for Supplementary Figure S1."""

import csv
import gzip
from collections import defaultdict
from pathlib import Path
import argparse

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import to_rgb
from matplotlib.patches import Patch
import numpy as np

HERE = Path(__file__).resolve().parents[1]
from palette import SEX, GENOTYPE
from figure_grid import size_inches

mpl.rcParams.update(
    {
        "font.family": "Arial",
        "mathtext.fontset": "custom",
        "mathtext.rm": "Arial",
        "svg.hashsalt": "forebrain-supplement",
        "font.size": 6.2,
        "pdf.fonttype": 42,
        "svg.fonttype": "none",
        "axes.linewidth": 0.65,
        "xtick.major.width": 0.6,
        "ytick.major.width": 0.6,
    }
)
PANELS = HERE / "panels"


def load(path):
    op = gzip.open if path.suffix == ".gz" else open
    with op(path, "rt") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def pastel(color):
    return 0.58 * np.array(to_rgb(color)) + 0.42


def minimal(ax):
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(length=2.5, pad=3)
    ax.tick_params(axis="x", length=0)


def litter_labels(ax, centers, categories):
    ax.set_xticks(centers, categories * 2)
    for c, label in zip(
        [np.mean(centers[:2]), np.mean(centers[2:])], ["Litter A", "Litter B"]
    ):
        ax.plot(
            [c - 0.68, c + 0.68],
            [-0.14, -0.14],
            transform=ax.get_xaxis_transform(),
            clip_on=False,
            lw=0.5,
            color="#999999",
        )
        ax.text(
            c, -0.18, label, transform=ax.get_xaxis_transform(), ha="center", va="top"
        )


def legend(fig, colors, x, y, soften=False):
    fig.legend(
        handles=[
            Patch(facecolor=pastel(c) if soften else c, label=k)
            for k, c in colors.items()
        ],
        loc="center",
        bbox_to_anchor=(x, y),
        frameon=False,
        ncol=1,
        handlelength=1,
        handletextpad=0.4,
        columnspacing=1.3,
        fontsize=5.8,
        borderaxespad=0,
        labelspacing=.24,
    )


def sex_plot(fig):
    lookup = {
        (r["litter"], r["sex"], r["genotype"]): r
        for r in load(HERE / "data/sex_audit/pseudobulk.tsv")
        if r["cohort"] == "all_called"
    }
    assert len(lookup) == 8
    for j, (gene, ticks) in enumerate(
        [("Xist", [0, 5, 10, 15, 20]), ("Uty", [0, 1, 2, 3])]
    ):
        ax = fig.add_axes([0.152 + 0.368 * j, 0.21, 0.305, 0.62])
        centers = [0, 0.88, 2.22, 3.1]
        for x, (lit, g) in zip(
            centers, [(l, g) for l in "AB" for g in ("Control", "Het")]
        ):
            for sex, dx in [("Female", -0.165), ("Male", 0.165)]:
                r = lookup[lit, sex, g]
                ax.bar(
                    x + dx,
                    10000 * int(r[f"{gene}_UMI"]) / int(r["total_UMI"]),
                    width=0.30,
                    color=SEX[sex],
                )
        ax.set_title(gene, fontstyle="italic", fontsize=6.8, pad=3)
        ax.set_yticks(ticks)
        ax.set_ylim(0, ticks[-1])
        ax.set_xlim(-0.5, 3.6)
        if not j:
            ax.set_ylabel("Marker UMIs per\n10,000 RNA UMIs")
        litter_labels(ax, centers, ["Ctrl", "Het"])
        minimal(ax)
    legend(fig, SEX, .913, .73)


samples = defaultdict(list)
for row in load(HERE / "data/S1BC_nuclei.tsv.gz"):
    samples[row["litter"], row["sex"], row["genotype"]].append(row)


def quality(fig, field):
    # Equal plotting areas. Panel C also holds the genotype key for both panels.
    width_mm = fig.get_figwidth() * 25.4
    left_mm = 13.3 if field == "umi" else 11.7
    ax = fig.add_axes([left_mm / width_mm, 0.21, 31.5 / width_mm, 0.62])
    centers = [0, 1, 2.45, 3.45]
    for x, (lit, sex) in zip(
        centers, [(l, s) for l in "AB" for s in ("Female", "Male")]
    ):
        for g, dx in [("Control", -0.20), ("Het", 0.20)]:
            raw = np.array([int(r[field]) for r in samples[lit, sex, g]])
            vals = np.log10(raw) if field == "umi" else raw
            pos = x + dx
            art = ax.violinplot(
                vals, positions=[pos], widths=0.38, points=160, showextrema=False
            )
            body = art["bodies"][0]
            body.set_facecolor(pastel(GENOTYPE[g]))
            body.set_edgecolor("none")
            body.set_alpha(1)
            lo, q1, med, q3, hi = np.percentile(vals, [5, 25, 50, 75, 95])
            ax.vlines(pos, lo, hi, lw=0.6, color="#454545")
            ax.add_patch(
                plt.Rectangle(
                    (pos - 0.043, q1),
                    0.086,
                    q3 - q1,
                    facecolor="white",
                    edgecolor="#454545",
                    lw=0.55,
                )
            )
            ax.hlines(med, pos - 0.043, pos + 0.043, color="#252525", lw=0.8)
    if field == "umi":
        ticks = [300, 1000, 3000, 10000, 30000]
        ax.set_yticks(np.log10(ticks), [f"{x:,}" for x in ticks])
        ax.set_ylabel("RNA UMIs per nucleus", labelpad=1.5)
    else:
        ax.set_yticks([0, 3000, 6000, 9000], ["0", "3,000", "6,000", "9,000"])
        ax.set_ylabel("Genes per nucleus", labelpad=1.5)
    ax.set_xlim(-0.54, 3.99)
    litter_labels(ax, centers, ["Female", "Male"])
    minimal(ax)
    if field == "genes":
        legend(fig, GENOTYPE, .885, .73, True)


def markers(fig):
    rows = load(HERE / "data/S1D_markers.tsv")
    types = [
        "RG1",
        "RG2",
        "Dorsal IPC",
        "Ventral IPC",
        "Cortical ExN",
        "Cajal-Retzius",
        "SPN",
        "MGE-CIN (Lhx6+)",
        "MGE-pallidal (Lhx8+)",
    ]
    # RG2 markers sit beside the cycling block, outside the lineage brackets.
    column_groups = {
        "Cycling": ("Cycling",),
        "Dorsal lineage": ("RG1", "Dorsal lineage"),
        "Ventral lineage": ("Ventral lineage", "Developing SPN", "MGE lineages"),
    }
    gene_groups = {r["gene"]: r["marker_group"] for r in rows}
    genes = [gene for members in column_groups.values()
             for gene, group in gene_groups.items() if group in members]
    end_cycling = sum(gene_groups[g] == "Cycling" for g in genes)
    genes[end_cycling:end_cycling] = ["Egfr", "Lrp2"]
    lookup = {(r["celltype"], r["gene"]): r for r in rows}
    ax = fig.add_axes([0.175, 0.222, 0.663, 0.638])
    means = np.array(
        [[float(lookup[t, g]["mean_per_10000"]) for g in genes] for t in types]
    )
    detection = np.array(
        [[float(lookup[t, g]["pct_detected"]) for g in genes] for t in types]
    )
    peaks = means.max(axis=0)
    assert np.all(peaks > 0)
    relative = 100 * means / peaks
    tiles = ax.pcolormesh(
        np.arange(len(genes) + 1) - 0.5,
        np.arange(len(types) + 1) - 0.5,
        relative,
        cmap="Purples",
        vmin=0,
        vmax=100,
        edgecolors="white",
        linewidth=0.6,
    )
    ix, iy = np.meshgrid(np.arange(len(genes)), np.arange(len(types)))
    ax.scatter(
        ix.ravel(),
        iy.ravel(),
        s=detection.ravel() * 0.56,
        facecolors="none",
        edgecolors=np.where(relative.ravel() > 57, "white", "#504957"),
        linewidths=0.52,
    )
    ax.set_xlim(-0.5, len(genes) - 0.5)
    ax.set_ylim(len(types) - 0.5, -0.5)
    ax.set_xticks(
        range(len(genes)),
        genes,
        fontstyle="italic",
        rotation=65,
        ha="right",
        rotation_mode="anchor",
        fontsize=6.1,
    )
    ax.set_yticks(
        range(len(types)),
        [f"{t} ({int(lookup[t, genes[0]]['n']):,})" for t in types],
        fontsize=6.15,
    )
    ax.spines[["right", "top"]].set_visible(False)
    ax.tick_params(length=0, pad=3)
    for last in [3, 5]:
        ax.axhline(last + 0.5, lw=1.35, color="white", zorder=2)
    for group, members in column_groups.items():
        js = [
            j
            for j, g in enumerate(genes)
            if gene_groups[g] in members
        ]
        left, right = min(js), max(js)
        ax.plot(
            [left - 0.35, right + 0.35],
            [1.02, 1.02],
            transform=ax.get_xaxis_transform(),
            color="#a9a3ac",
            lw=0.65,
            clip_on=False,
        )
        ax.text(
            (left + right) / 2,
            1.058,
            group,
            transform=ax.get_xaxis_transform(),
            ha="center",
            va="bottom",
            fontsize=5.8,
        )
    # The two keys share a column immediately to the right of the matrix.
    cax = fig.add_axes([.875, .631, .105, .041])
    cb = fig.colorbar(tiles, cax=cax, orientation="horizontal", ticks=[0, 50, 100])
    cb.solids.set_rasterized(False)
    cb.ax.tick_params(labelsize=6, length=2, pad=2)
    cb.outline.set_linewidth(.45)
    cax.set_title("Expression\n(% of gene maximum)", fontsize=6, pad=3)
    handles = [
        ax.scatter([], [], s=v * .56, edgecolors="#504957", facecolors="none", linewidths=.52)
        for v in (10, 40, 80)
    ]
    fig.legend(handles, ["10%", "40%", "80%"], title="Nuclei detecting gene",
               loc="center", bbox_to_anchor=(.927, .34), ncol=1, frameon=False,
               fontsize=6, title_fontsize=6, handletextpad=.4, labelspacing=.4)


def rg_comparison(fig):
    rows = load(HERE / "data/S1E_RG1_RG2_markers.tsv")
    group_names = list(dict.fromkeys(row["marker_group"] for row in rows))
    colors = ["#463B70", "#916329", "#28776E"]
    for i, (group, color) in enumerate(zip(group_names, colors)):
        ax = fig.add_axes([0.083 + i * 0.284, 0.25, 0.196, 0.565])
        subset = [row for row in rows if row["marker_group"] == group]
        ax.axvline(0, color="#999999", lw=0.65, zorder=0)
        for y, row in enumerate(subset):
            value = float(row["log2FC_RG2_vs_RG1"])
            ax.hlines(y, min(0, value), max(0, value), color=color, lw=1.1)
            ax.scatter(
                value,
                y,
                s=16,
                facecolor=color if float(row["BH_FDR"]) < 0.05 else "white",
                edgecolor=color,
                linewidth=0.95,
                zorder=3,
            )
        ax.set_title(group, fontsize=6.5, pad=4)
        ax.set_yticks(
            range(len(subset)), [r["gene"] for r in subset], fontstyle="italic"
        )
        ax.set_ylim(4.5, -0.5)
        ax.set_xlim(-3.6, 3.6)
        ax.set_xticks([-3, 0, 3])
        minimal(ax)
        ax.spines["left"].set_visible(False)
        ax.tick_params(axis="y", length=0)
    fig.text(.458, .036, r"Higher in RG1   ←   $\mathrm{log}_{2}$(RG2 / RG1)   →   Higher in RG2",
             ha="center", fontsize=7.4)
    handles = [plt.Line2D([], [], ls="", marker="o", ms=4, mec="#444444", mfc=fill)
               for fill in ("#444444", "white")]
    fig.legend(handles, ["FDR < 0.05", "FDR ≥ 0.05"], loc="center",
               bbox_to_anchor=(.928, .52), frameon=False, fontsize=6.3, handletextpad=.3)


def main():
    panels = {
        "S1A": sex_plot,
        "S1B": lambda fig: quality(fig, "umi"),
        "S1C": lambda fig: quality(fig, "genes"),
        "S1D": markers,
        "S1E": rg_comparison,
    }
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "panels",
        nargs="*",
        metavar="PANEL",
        help="Panel labels S1A through S1E (default: all)",
    )
    PANELS.mkdir(exist_ok=True)
    names = parser.parse_args().panels or list(panels)
    for name in names:
        if name not in panels:
            parser.error(f"Unknown panel {name!r}. Choose from {', '.join(panels)}.")
    for name in names:
        fig = plt.figure(figsize=size_inches(name))
        panels[name](fig)
        for extension in ("pdf", "svg"):
            fig.savefig(PANELS / f"{name}.{extension}")
        if name in ("S1D", "S1E"):
            fig.savefig(PANELS / f"{name}.png", dpi=210)
        plt.close(fig)


if __name__ == "__main__":
    main()
