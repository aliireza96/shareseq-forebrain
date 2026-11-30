"""Rebuild Figure S4 at print size and copy the approved Figure 4 artwork."""
import os
from pathlib import Path
from shutil import copy2
import subprocess
import xml.etree.ElementTree as ET

HERE = Path(__file__).resolve().parents[1]
WORK = HERE / ".work"
WORK.mkdir(exist_ok=True)
(WORK / "tmp").mkdir(exist_ok=True)
os.environ.update(MPLCONFIGDIR=str(WORK / "matplotlib"), TMPDIR=str(WORK / "tmp"),
                  XDG_CACHE_HOME=str(WORK / "cache"))

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.patches import Patch
from matplotlib.ticker import NullLocator
import numpy as np
import pandas as pd
from PyPDF2 import PdfFileReader, PdfFileWriter

DATA = HERE / "data"
PANELS = HERE / "panels"
TEAL, OCHRE, GREY = "#01665E", "#8C510A", "#BDBDBD"
INK, MUTED = "#303030", "#595959"
SEX = {"female": "#d72c78", "male": "#278ab6"}
GENO = {"Control": GREY, "Het": "#595959"}
EFFECT = "Motif accessibility, Het − Control"
SVG = "http://www.w3.org/2000/svg"
XLINK = "http://www.w3.org/1999/xlink"
ET.register_namespace("", SVG)
ET.register_namespace("xlink", XLINK)
mpl.rcParams.update({
    "font.family": "Arial", "font.size": 6.5, "text.color": INK,
    "axes.labelcolor": INK, "axes.edgecolor": INK, "axes.linewidth": .55,
    "axes.spines.top": False, "axes.spines.right": False, "axes.grid": False,
    "xtick.color": INK, "ytick.color": INK, "xtick.labelsize": 6.5, "ytick.labelsize": 6.5,
    "xtick.major.size": 2.5, "ytick.major.size": 2, "xtick.major.width": .55,
    "ytick.major.width": .55, "xtick.major.pad": 2.4, "ytick.major.pad": 2.4,
    "axes.labelsize": 6.8, "axes.labelpad": 3.5, "legend.fontsize": 6.5,
    "legend.frameon": False, "pdf.fonttype": 42, "svg.fonttype": "none",
    "mathtext.fontset": "custom", "mathtext.rm": "Arial", "mathtext.it": "Arial:italic",
    "mathtext.bf": "Arial:bold", "mathtext.default": "regular",
    "savefig.facecolor": "white", "figure.facecolor": "white"
})
font_manager.findfont("Arial", fallback_to_default=False)


def read(name):
    return pd.read_csv(DATA / name, sep="\t")


def canvas(width, height, label):
    fig = plt.figure(figsize=(width / 72, height / 72))
    fig.text(1 / width, 1 - 2 / height, label[-1], fontsize=9, weight="bold", va="top")
    return fig


def axes(fig, left, top, right, bottom):
    w, h = fig.get_size_inches() * 72
    return fig.add_axes([left / w, bottom / h, (w-left-right) / w, (h-top-bottom) / h])


def yrows(ax, ys, labels, bounds):
    ax.set_yticks(ys)
    ax.set_yticklabels(labels)
    ax.set_ylim(*bounds)
    ax.tick_params(axis="y", length=0, pad=3)


def key(fig, items, x, y):
    w, h = fig.get_size_inches() * 72
    handles = [Patch(facecolor=color, label=label) for label, color in items]
    fig.legend(handles=handles, loc="center left", bbox_to_anchor=(x/w, 1-y/h),
               borderaxespad=0, borderpad=0, ncol=len(handles), columnspacing=1.2,
               handlelength=.9, handleheight=.65, handletextpad=.4)


def motif(label, w, h):
    all_motifs = read("selected_motifs.tsv")
    population = "MGE-pallidal (Lhx8+)"
    d = all_motifs[all_motifs.population == population].sort_values("effect_screen", ascending=False)
    fig = canvas(w, h, label)
    fig.text(.5, 1 - 3/h, population, ha="center", va="top", weight="bold", fontsize=7)
    ax = axes(fig, 42, 19, 4, 31)
    limit = np.ceil(all_motifs.effect_screen.abs().max()*20)/20 + .015
    ax.axvline(0, lw=.55, color=MUTED, zorder=1)
    ax.barh(np.arange(len(d)), d.effect_screen, color=np.where(d.effect_screen<0, TEAL, OCHRE),
            height=.66, zorder=2)
    yrows(ax, np.arange(len(d)), d.motif, (len(d)-.45, -.55))
    ax.set(xlim=(-limit,limit), xticks=[-.4,-.2,0,.2,.4])
    effect_label(fig)
    return fig


def effect_label(fig):
    fig.text(.5, .025, EFFECT, ha="center", va="bottom", fontsize=6.8)


def embryo_qc(label, w, h, metric, ylabel):
    fig = canvas(w, h, label)
    key(fig, GENO.items(), 26, 11)
    ax = axes(fig, 36, 23, 2, 27)
    d = read("S4ABC_nucleus_QC.tsv.gz")
    embryos = read("S4ABC_embryo_QC.tsv")
    rng = np.random.default_rng(19)
    positions = []
    for i, r in enumerate(embryos.itertuples()):
        values = d[(d.litter == r.litter) & (d.sex == r.sex) & (d.zygosity == r.zygosity)][metric]
        pos = (i//2)*2.65 + (i%2)
        positions.append(pos)
        color = GENO[r.zygosity]
        ax.scatter(pos + rng.uniform(-.32,.32,len(values)), values, s=.74,
                   c=color, alpha=.42, linewidths=0, zorder=1)
        ax.boxplot(values, positions=[pos], widths=.56, showfliers=False, patch_artist=True,
                   manage_ticks=False, boxprops=dict(facecolor=color, edgecolor=INK, linewidth=.6),
                   medianprops=dict(color="white" if r.zygosity=="Het" else INK, linewidth=1),
                   whiskerprops=dict(color=INK,linewidth=.6), capprops=dict(color=INK,linewidth=.6))
    centers = np.array(positions).reshape(4,2).mean(axis=1)
    labels = [r.litter + (" ♀" if r.sex == "Female" else " ♂") for r in embryos.iloc[::2].itertuples()]
    ax.set_xticks(centers)
    ax.set_xticklabels(labels)
    ax.set(xlim=(-.72, positions[-1]+.72), ylabel=ylabel)
    ax.tick_params(axis="x", length=0, pad=4)
    if metric == "fragments":
        ax.set_yscale("log")
        ax.set_ylim(1.6, 16000)
        ax.set_yticks([2,10,100,1000,10000])
        ax.set_yticklabels(["2","10","100","1,000","10,000"])
        ax.yaxis.set_minor_locator(NullLocator())
    elif metric == "TSS":
        ax.set_yscale("function", functions=(np.sqrt,np.square))
        ax.set_ylim(0,53)
        ax.set_yticks([0,2,5,10,20,35,50])
    else:
        ax.set(ylim=(0,75), yticks=[0,20,40,60])
    return fig


def lengths(label,w,h):
    fig = canvas(w,h,label)
    ax = axes(fig, 31, 23, 8, 27)
    d = read("S4D_fragment_profile.tsv")
    for litter, color, style in [("A", INK, "-"), ("B", "#777777", "--")]:
        group = d[d.litter == litter]
        # Bins below 50 bp are partial (litter A starts at 43 bp); show the profile from 50 bp.
        group = group[group.midpoint >= 50]
        ax.plot(group.midpoint, 100*group.fraction, ls=style, color=color, lw=1.0, label=f"Litter {litter}")
    fig.legend(handles=ax.lines, loc="center left", bbox_to_anchor=(19/w,1-11/h),
               ncol=2, columnspacing=1.1, handlelength=1.3, borderaxespad=0, borderpad=0)
    ax.set_yscale("log")
    for position, name in [(200, "mono"), (400, "di")]:
        ax.axvline(position, ls=":", lw=.6, color="#B0B0B0", zorder=0)
        ax.annotate(name, (position, .96), xycoords=ax.get_xaxis_transform(),
                    xytext=(0, 0), ha="center",
                    textcoords="offset points", va="top",
                    bbox=dict(facecolor="white", edgecolor="none", pad=.6),
                    fontsize=6.2, color="#696969")
    ax.set(xticks=[200,400,600,800,1000], xlim=(50,1010), ylim=(.01,10),
           xlabel="Fragment length (bp)", ylabel="Fragments per 10 bp bin (%)")
    ax.set_yticks([.01,.1,1,10])
    ax.set_yticklabels(["0.01","0.1","1","10"])
    ax.yaxis.set_minor_locator(NullLocator())
    return fig


def interval(ax, y, effect, lo, hi, color, marker="o", size=4.3):
    if np.isfinite(lo):
        ax.hlines(y, lo, hi, lw=.85, color=color, zorder=2)
    ax.plot(effect, y, marker=marker, markersize=size, markeredgewidth=0,
            color=color, zorder=3)


def pair_forest(label,w,h):
    fig = canvas(w,h,label)
    ax = axes(fig, 39, 17, 23, 31)
    fig.text(.56, 1 - 2.2/h, "RG1, RG2, dorsal IPC,\ncortical ExN", ha="center", va="top", weight="bold", fontsize=6.4, linespacing=1.0)
    d = read("S4E_dorsal_CTCF.tsv")
    ys = [0,1,2,3,4.65,6.1]
    ax.axvline(0, color="#909090", lw=.55)
    for y, r in zip(ys, d.itertuples()):
        sex = r.label.split()[-1]
        interval(ax, y, r.effect, r.lo, r.hi, SEX.get(sex, TEAL),
                 marker="o" if sex in SEX else "D", size=4.3 if sex in SEX else 6.1)
        ax.text(1.04, y, f"{r.effect:.3f}".replace("-", "−"), va="center",
                transform=ax.get_yaxis_transform(), fontsize=6.3)
    yrows(ax, ys, list(d.label[:5])+["Depth +\npseudotime\nmatched"], (7.3,-.7))
    ax.set(xlim=(-.4,.16), xticks=[-.4,-.2,0,.1])
    ax.set_xticklabels(["−0.4", "−0.2", "0", "0.1"])
    effect_label(fig)
    return fig


def chip_overlap(label, w, h):
    source = pd.read_csv(DATA / "06_ctcf_chip_overlap.tsv", sep="\t",
                         float_precision="round_trip").set_index(["stage", "set", "summary"])
    motif_row = source.loc[("E14.5", "CTCF_motif", "fixed set")]
    matched = source.loc[("E14.5", "matched_nonmotif", "100-draw mean")]
    fig = canvas(w, h, label)
    ax = axes(fig, 26, 21, 2, 31)
    ax.bar([0, 1], [motif_row.percent, matched.percent], width=.57, color=[TEAL, GREY])
    ax.errorbar(1, matched.percent, yerr=matched.sd_percentage_points, fmt="none",
                ecolor=INK, elinewidth=.5, capsize=2.5, capthick=.5)
    for x, pct in enumerate([motif_row.percent, matched.percent]):
        ax.annotate(f"{pct:.2f}%", (x, pct), xytext=(0, 3), textcoords="offset points",
                    va="bottom", ha="center", fontsize=6.5)
    ax.set(xlim=(-.55, 1.55), ylim=(0, 85), xticks=[0, 1], yticks=[0, 20, 40, 60, 80],
           ylabel="Peaks overlapping CTCF ChIP (%)")
    ax.set_xticklabels(["CTCF motif", "Matched peaks"])
    ax.tick_params(axis="x", length=0, pad=4)
    fig.text(.55, 1-3/h, "E14.5 forebrain", ha="center", va="top", weight="bold", fontsize=7)
    return fig


def sensitivity(label, w, h):
    source = pd.read_csv(DATA / "15_sensitivity_residualized.tsv", sep="\t",
                         float_precision="round_trip").set_index(
                             ["set", "reference", "scope", "litter", "sex"], verify_integrity=True)
    rows = [("litter_sex", litter, sex) for litter in ("run2", "prev1")
            for sex in ("Female", "Male")] + [("combined", "Both", "Both")]
    blocks = [("CTCF_motif", "matched_nonmotif", "CTCF motif − matched non-motif"),
              ("matched_anchor_chip", "matched_anchor_no_chip", "Anchors: CTCF ChIP+ − ChIP−\n(matched)")]
    fig = canvas(w, h, label)
    for i, (sites, reference, title) in enumerate(blocks):
        top = 13 if i == 0 else 80
        header_top = 3 if i == 0 else 61
        fig.text(.53, 1-header_top/h, title, ha="center", va="top", weight="bold", fontsize=6.4)
        ax = axes(fig, 37, top, 5, h-58 if i == 0 else 31)
        ax.axvline(0, color="#909090", lw=.55)
        for y, row in enumerate(rows):
            estimate = source.loc[(sites, reference, *row)]
            error = 1.96 * estimate.SE
            combined = row[0] == "combined"
            interval(ax, y, estimate.effect, estimate.effect-error, estimate.effect+error,
                     INK if combined else SEX[row[2].lower()], "D" if combined else "o",
                     4.5 if combined else 3.8)
        yrows(ax, range(5), ["A female", "A male", "B female", "B male", "Combined"], (4.55, -.55))
        ax.set(xlim=(-.48, .16), xticks=[-.4, -.2, 0, .1])
        ax.set_xticklabels(["−0.4", "−0.2", "0", "0.1"])
        ax.spines["left"].set_visible(False)
        if i == 0:
            ax.xaxis.set_visible(False)
            ax.spines["bottom"].set_visible(False)
    fig.text(.5, .025, "Het − Control, CTCF sites\nminus matched sites", ha="center",
             va="bottom", fontsize=6.8)
    return fig


PT_PER_MM = 72 / 25.4


def grid_row(labels, top, width, height):
    """Convert the 3 mm margin and gutter grid to native PDF points."""
    return {label: tuple(mm * PT_PER_MM for mm in (3 + i*(width+3), top, width, height))
            for i, label in enumerate(labels)}


SUPP = {
    **grid_row(("S4A", "S4B", "S4C", "S4D"), 3, 42, 55),
    **grid_row(("S4E", "S4F", "S4G", "S4H"), 61, 42, 55),
}
QC = {"S4A":("fragments","Unique fragments per nucleus"),
      "S4B":("TSS","TSS enrichment"),
      "S4C":("FRiP","Fragments in peaks (%)")}


def make_panel(label, width, height):
    if label in QC:
        return embryo_qc(label,width,height,*QC[label])
    plots = {"S4D": lengths, "S4E": chip_overlap, "S4F": pair_forest,
             "S4G": sensitivity, "S4H": motif}
    return plots[label](label,width,height)


def svg_group(label, x, y):
    panel = ET.parse(PANELS / f"{label}.svg").getroot()
    # Prefix IDs before embedding to keep clipping paths and repeated glyphs panel-local.
    for elem in panel.iter():
        if "id" in elem.attrib:
            elem.set("id",label+"_"+elem.get("id"))
        for key,value in elem.attrib.copy().items():
            if "url(#" in value:
                elem.set(key,value.replace("url(#","url(#"+label+"_"))
            elif key == "{"+XLINK+"}href" and value.startswith("#"):
                elem.set(key,"#"+label+"_"+value[1:])
    g = ET.Element("{"+SVG+"}g", {"id":label, "transform":f"translate({x} {y})"})
    for child in panel:
        if child.tag != "{"+SVG+"}metadata":
            g.append(child)
    return g


def assemble(name, layout, width, height):
    pdf = PdfFileWriter()
    pdf._header = b"%PDF-1.4"  # The source panels use PDF transparency.
    page = pdf.addBlankPage(width=width,height=height)
    svg = ET.Element("{"+SVG+"}svg", {"width":f"{width}pt", "height":f"{height}pt",
                                      "viewBox":f"0 0 {width} {height}", "version":"1.1"})
    ET.SubElement(svg,"{"+SVG+"}rect",width=str(width),height=str(height),fill="white")
    # Retain readers until all font streams have been written by PyPDF2.
    readers = []
    for label,(x,y,w,h) in layout.items():
        reader = PdfFileReader(str(PANELS / f"{label}.pdf"))
        readers.append(reader)
        page.mergeTranslatedPage(reader.getPage(0), x, height-y-h)
        svg.append(svg_group(label,x,y))
    with (HERE / f"{name}.pdf").open("wb") as output:
        pdf.write(output)
    ET.ElementTree(svg).write(HERE / f"{name}.svg", encoding="utf-8", xml_declaration=True)
    rasterize(HERE / f"{name}.pdf", HERE / name, 300)


def rasterize(pdf, prefix, dpi):
    subprocess.run(["pdftoppm","-r",str(dpi),"-png","-singlefile",str(pdf),str(prefix)],check=True)


if __name__ == "__main__":
    PANELS.mkdir(exist_ok=True)
    for label,(_,_,w,h) in SUPP.items():
        fig = make_panel(label,w,h)
        for ext in ["pdf","svg"]:
            fig.savefig(PANELS / f"{label}.{ext}",format=ext)
        plt.close(fig)
    assemble("Figure_S4_v5", SUPP, 183 * PT_PER_MM, 119 * PT_PER_MM)
    print("Exported eight S4 panel pairs and the assembled page. Figure 4 is built by 02b_plot_figure4.py.")
