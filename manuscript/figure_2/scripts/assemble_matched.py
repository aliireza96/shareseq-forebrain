"""Draw Figures 2 and S2 at print size from the frozen plot tables."""
from functools import partial

import numpy as np
from matplotlib.cm import ScalarMappable
from matplotlib.colors import Normalize
from matplotlib.lines import Line2D

from depth_matched_figures import MAIN_DENSITIES, SUPPLEMENT_DENSITIES, plot_curves
from panel_data import DATA, FIG, LITTERS, SEXES, TYPES, read
from print_layout import render
from reference_maps import EL, GEN, SEX, STAGES, plain, swatches

GENOTYPE_KEY = [Line2D([], [], color=c, lw=1.5, label=g) for g, c in GEN.items()]
POSITION = "Pseudotime relative to the within-litter Control median"


def atlas(box):
    data = read(DATA / "2A_display_nuclei.tsv")
    limits = [(min(float(r[k]) for r in data) - .3, max(float(r[k]) for r in data) + .3)
              for k in ("x", "y")]
    rng = np.random.default_rng(42)
    for i, sex in enumerate(SEXES):
        for j, genotype in enumerate(GEN):
            ax = box.axes(6 + 41.5*j, 5 + 33*i, 40, 32.5)
            cells = [r for litter in LITTERS for r in data
                     if (r["litter"], r["sex"], r["genotype"]) == (litter, sex, genotype)]
            cells = [cells[k] for k in rng.permutation(len(cells))]
            for projected in (False, True):
                sub = [r for r in cells if bool(r["percentile"]) == projected]
                style = (dict(c=[float(r["percentile"]) for r in sub], cmap=EL, vmin=0, vmax=100)
                         if projected else dict(c="#bdbdbd"))
                points = ax.scatter([float(r["x"]) for r in sub], [float(r["y"]) for r in sub],
                                    s=1.5, lw=0, **style)
            ax.set(xlim=limits[0], ylim=limits[1], aspect="equal", xticks=[], yticks=[])
            ax.spines[:].set_visible(False)
            if i == 0:
                ax.set_title(genotype, color=GEN[genotype], weight="bold", pad=1)
            if j == 0:
                ax.set_ylabel(sex, color=SEX[sex], weight="bold", labelpad=1)
    cax = box.axes(24, 72, 45, 2)
    bar = box.figure.colorbar(points, cax=cax, orientation="horizontal", ticks=[0, 50, 100])
    bar.ax.set_xticklabels(["0 · early", "50", "100 · late"])
    bar.ax.tick_params(length=2, pad=1)
    bar.set_label("Position on reference (percentile)", labelpad=1.2)


def forest(box):
    rows = read(DATA / "2B_conference_method_AB.tsv")
    low = min(float(r["lo"]) for r in rows)
    high = max(float(r["hi"]) for r in rows)
    pad = .05 * (high - low)
    for section, pops, top in [("Dorsal", TYPES[:3], 4), ("Ventral", TYPES[3:], 32)]:
        height = len(pops) * 8.1
        ax = box.axes(25, top, 61, height)
        ax.axvline(0, color="#333333", lw=.85)
        for r in rows:
            if r["section"] != section:
                continue
            female = r["sex"] == "Female"
            y = pops.index(r["telen_label"]) + (-.155 if female else .155)
            color = SEX[r["sex"]]
            ax.hlines(y, float(r["lo"]), float(r["hi"]), color=color, lw=1)
            ax.plot(float(r["shift"]), y, marker="o", ms=3.5, ls="", mec=color, mew=.8,
                    mfc=color if r["sig"] == "TRUE" else "none")
        ax.set(xlim=(low-pad, high+pad), ylim=(len(pops)-.4, -.6), yticks=range(len(pops)))
        ax.set_yticklabels(pops)
        plain(ax)
        ax.tick_params(pad=1.5)
        box.text(2.7, top+height/2, section, ha="center", va="center", rotation=90, weight="bold")
        ax.spines["bottom"].set_visible(section == "Ventral")
        ax.tick_params(axis="x", bottom=section == "Ventral", labelbottom=section == "Ventral")
        ax.set_xticks([-7.5, -5, -2.5, 0, 2.5, 5], ["-7.5", "-5.0", "-2.5", "0.0", "2.5", "5.0"])
    box.text(25, 71, "<-- earlier in Het", va="center")
    box.text(86, 71, "later in Het -->", ha="right", va="center")
    box.text(55.5, 75, "shift in developmental position", ha="center", va="center")
    handles = [Line2D([], [], color=c, lw=.85, marker="o", ms=3.4, label=s) for s, c in SEX.items()]
    handles += [Line2D([], [], ls="", marker="o", mec="#404040", ms=3.4, mfc=fill, label=lab)
                for fill, lab in [("#404040", "FDR < 0.05"), ("none", "not significant")]]
    box.legend(47, 81, handles=handles, ncol=4, fontsize=6.2,
               handlelength=1.1, columnspacing=.9, handletextpad=.35)


def densities(box, rows, supplement):
    pops = SUPPLEMENT_DENSITIES if supplement else MAIN_DENSITIES
    for col, pop in enumerate(pops):
        group = [r for r in rows if r["population"] == pop]
        if supplement:
            left, width = 15 + col*56.5, 50
            box.text(left+width/2, 2.4, pop, ha="center", va="center", weight="bold", fontsize=7)
            y_ticks = [0, .25 if col == 0 else .08]
            x_ticks = [(-8, 0, 8), (-15, 0, 15), (-10, 0, 10, 20)][col]
        else:
            box.text(48.5 + col*91, 1.8, pop, ha="center", va="center", weight="bold", fontsize=7)
            y_ticks = [0, .08 if col == 0 else .15]
            x_ticks = [(-10, 0, 10), (-10, -5, 0, 5)][col]
        base = None
        for i, sex in enumerate(SEXES):
            if supplement:
                ax = box.axes(left, 6+22*i, width, 19, sharex=base, sharey=base)
                ax.tick_params(axis="x", bottom=i == 1, labelbottom=i == 1)
                if col == 0:
                    box.text(4.9, 15.5+22*i, sex, ha="center", va="center", rotation=90,
                             color=SEX[sex], weight="bold")
            else:
                ax = box.axes(9.3 + (2*col+i)*45.5, 9, 32.9, 20, sharex=base, sharey=base)
                ax.set_title(sex, pad=1.2, fontsize=6.5)
                ax.tick_params(labelleft=i == 0)
                if col == i == 0:
                    ax.set_ylabel("Density", labelpad=1)
            if base is None:
                base = ax
            plot_curves(ax, group, sex)
            plain(ax)
            ax.tick_params(length=2, pad=1.3)
            ax.set_xticks(x_ticks)
            ax.set_yticks(y_ticks, [f"{v:.2f}" for v in y_ticks])
        if supplement:
            base.set_ylim(0, max(r["density"] for r in group)*1.09)
        else:
            base.set_ylim(bottom=0)
    if supplement:
        box.text(.7, 26.5, "Density", rotation=90, va="center", ha="center")
    y = 57 if supplement else 37
    box.text(82, y, POSITION, ha="center", va="center")
    box.legend(149, y, handles=GENOTYPE_KEY, ncol=2, handlelength=1.4,
               columnspacing=.9, handletextpad=.35)


def reference_maps(box):
    data = read(DATA / "2A_reference_maps.tsv.gz")
    groups = [("dorsal", "Dorsal cortex · Di Bella", ["Radial glia"]),
              ("LGE", "LGE · Mayer", ["Radial glia", "Cycling / IPC"]),
              ("MGE", "MGE · Mayer", ["Cycling / IPC"])]
    width = (box.width-6)/3
    for j, (lineage, header, roots) in enumerate(groups):
        x = j*(width+3)
        ax = box.axes(x, 5, width, 35)
        sub = [r for r in data if r["lineage"] == lineage]
        xy = np.array([(float(r["x"]), float(r["y"])) for r in sub])
        stages = np.array([r["stage"] for r in sub])
        order = np.random.default_rng(2).permutation(len(sub))
        ax.scatter(*xy[order].T, c=[STAGES[s] for s in stages[order]], s=.78, lw=0, alpha=.8)
        for root in roots:
            ax.scatter(*np.median(xy[stages == root], axis=0), marker="*", facecolor="white",
                       edgecolor="#222222", lw=.7, s=37, zorder=4)
        ax.set_aspect("equal", adjustable="datalim")
        ax.set_axis_off()
        box.text(x + width/2, 2, header, fontsize=7, va="center", ha="center")
    labels = swatches(STAGES) + [Line2D([], [], marker="*", ms=6.5, mfc="white",
                                 mec="#222", ls="", label="Root population")]
    box.legend(box.width/2, 44, handles=labels, ncol=5, handlelength=1,
               handletextpad=.4, columnspacing=1.1)


def reference_markers(box):
    rows = read(DATA / "S2_reference_markers.tsv")
    groups = [
        ("dorsal", "Dorsal cortex", ["Radial glia", "Cycling / IPC", "Neuron"],
         ["Radial glia", "IPC", "Excitatory neuron"]),
        ("LGE", "Lateral ganglionic eminence", ["Radial glia", "Cycling / IPC", "Neuron"],
         ["Apical progenitor", "Cycling progenitor", "Immature SPN"]),
        ("MGE", "Medial ganglionic eminence", ["Cycling / IPC", "Transitional", "Neuron"],
         ["Cycling progenitor", "Transitional progenitor", "Interneuron"]),
    ]
    norm = Normalize(0, np.ceil(max(float(r["logmean"]) for r in rows)))
    for i, (lineage, title, stages, labels) in enumerate(groups):
        sub = [r for r in rows if r["lineage"] == lineage]
        genes = list(dict.fromkeys(r["gene"] for r in sub))
        top = i*28
        ax = box.axes(26, top+5, len(genes)*6, 13.5)
        ax.scatter([genes.index(r["gene"]) for r in sub], [stages.index(r["state"]) for r in sub],
                   s=[.39*float(r["pct"]) for r in sub], c=[float(r["logmean"]) for r in sub],
                   cmap="Purples", norm=norm, edgecolors="#635a70", linewidths=.3)
        ax.set(xlim=(-.5, len(genes)-.5), ylim=(2.5, -.5))
        ax.set_xticks(range(len(genes)), genes, rotation=48, ha="right", rotation_mode="anchor",
                      fontsize=6.2, fontstyle="italic")
        ax.set_yticks(range(3), labels)
        box.text(26, top+1.6, title, weight="bold", fontsize=7, va="center")
        ax.tick_params(length=0, pad=1.4)
        ax.spines[:].set_visible(False)
    cax = box.axes(140, 31, 35, 2.2)
    box.figure.colorbar(ScalarMappable(norm=norm, cmap="Purples"), cax=cax,
                        orientation="horizontal", ticks=range(int(norm.vmax)+1))
    cax.tick_params(length=2, pad=1)
    cax.set_title("log(1 + mean RNA per 10,000)", fontsize=6.5, pad=2.3)
    handles = [Line2D([], [], ls="", marker="o", ms=np.sqrt(.39*pct), mfc="#c4b7d5",
                      mec="#635a70", mew=.3, label=f"{pct}%") for pct in (10, 50, 100)]
    box.legend(157.5, 47, handles=handles, title="Cells expressing gene", ncol=3,
               title_fontsize=6.5, handlelength=.8, columnspacing=.8, handletextpad=.3)


if __name__ == "__main__":
    rows = read(DATA / "2C_S2C_matched_densities.tsv")
    for r in rows:
        for field in ("position", "density"):
            r[field] = float(r[field])
    render(FIG, "Figure_2", 132, [
        ("A", "2A_four_UMAPs", (2, 2, 89, 85), atlas),
        ("B", "2B_conference_method_AB", (94, 2, 87, 85), forest),
        ("C", "2C_dorsal_examples", (2, 90, 179, 40), partial(densities, rows=rows, supplement=False)),
    ], ("pdf", "png"))
    render(FIG, "Figure_S2", 206, [
        ("A", "S2A_reference_maps", (2, 2, 179, 48), reference_maps),
        ("B", "S2B_reference_markers", (2, 53, 179, 83), reference_markers),
        ("C", "S2C_population_densities", (2, 139, 179, 65), partial(densities, rows=rows, supplement=True)),
    ], ("pdf", "png"))
