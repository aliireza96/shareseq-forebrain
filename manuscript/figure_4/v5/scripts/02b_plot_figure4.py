"""Draw individual vector panels and place the exported panels on two unscaled pages."""
import os
from pathlib import Path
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


def volcano(label, w, h):
    d = read("4A_volcano.tsv")
    c = d.loc[d.TF == "CTCF"].squeeze()
    fig = canvas(w, h, label)
    ax = axes(fig, 32, 18, 11, 29)
    bg = d[d.TF != "CTCF"]
    ax.scatter(bg.eff, -np.log10(bg.p), s=6, c=GREY, linewidths=0)
    y = -np.log10(c.p)
    ax.scatter(c.eff, y, s=15, c=TEAL, linewidths=0, zorder=3)
    ax.annotate("CTCF", xy=(c.eff, y), xytext=(14, -5), textcoords="offset points",
                va="center", fontsize=7, color=TEAL,
                arrowprops=dict(arrowstyle="-", lw=.65, color=TEAL, shrinkA=1, shrinkB=2.5))
    ax.set(xlim=(-.10, .10), ylim=(0, 4), xticks=[-.1,-.05,0,.05,.1],
           yticks=range(5), xlabel=EFFECT)
    ax.set_ylabel("−log$_{10}$ P", fontsize=7.2)  # 5.04 pt subscript at print size.
    fig.text(1 - 11 / w, 1 - 4 / h, "All populations · 8 embryos", ha="right", va="top",
             fontsize=6.2, color="#6E6E6E")
    return fig


def counts(label, w, h):
    d = read("4B_counts.tsv")
    root = HERE.parents[2]
    floor = pd.read_csv(root / "study/motif_screen/tables/"
                        "V_fdr_floor_by_celltype.tsv", sep="\t").set_index("cell_type")
    spn = pd.read_csv(root / "study/downstream/"
                      "telencephalon_ATAC_analysis/motifs/expression_gated_celltype_screen/"
                      "SPN/SPN_all_motifs_expression_gated.tsv.gz", sep="\t")
    # The floor table counts expression-gated motifs with a resampling statistic.
    tested = floor.gated.to_dict()
    tested_spn = spn[spn.expression_gate & spn.sign_consistency.notna()]
    assert tested_spn.feature.is_unique and tested_spn.FDR.notna().all()
    tested["SPN"] = len(tested_spn)
    assert d.set_index("population").loc[floor.index].sum(axis=1).eq(floor.candidates).all()
    fig = canvas(w, h, label)
    key(fig, [("Lower in Het", TEAL), ("Higher in Het", OCHRE)], 82, 12)
    fig.text(1 - 2 / w, 1 - 1.2 / h, "Litter A female pair (B–H)", ha="right", va="top",
             fontsize=6.2, color="#6E6E6E")
    ax = axes(fig, 80, 23, 31, 29)
    ys = np.arange(len(d), dtype=float)
    ys[3:] += .56
    ax.barh(ys, d.lower, height=.67, color=TEAL)
    ax.barh(ys, d.higher, height=.67, left=d.lower, color=OCHRE)
    for y, r in zip(ys, d.itertuples()):
        for count, left in [(r.lower, 0), (r.higher, r.lower)]:
            if count:
                ax.text(left + count/2, y, str(count), color="white",
                        ha="center", va="center", fontsize=6.5)
        total = r.lower + r.higher
        ax.annotate(f"{total} / {tested[r.population]}", (total, y), xytext=(3, 0),
                    textcoords="offset points", va="center", fontsize=6.5)
    yrows(ax, ys, d.population, (ys[-1]+.6, -.6))
    ax.set(xlim=(0,20), xticks=[0,5,10,15,20], xlabel="Candidate motifs (FDR < 0.10)")
    # Brackets use panel-space x and row-space y so they clear all population names.
    transform = mpl.transforms.blended_transform_factory(fig.transFigure, ax.transData)
    for group, first, last in [("Dorsal", ys[0], ys[2]), ("Ventral", ys[3], ys[7])]:
        a, b = first-.32, last+.32
        ax.plot(np.array([16,13,13,16])/w, [a,a,b,b], color=MUTED,
                lw=.5, transform=transform, clip_on=False)
        ax.text(6/w, (a+b)/2, group, rotation=90, ha="center", va="center",
                fontsize=6.5, color=MUTED, transform=transform)
    return fig


def motif(label, w, h):
    all_motifs = read("selected_motifs.tsv")
    population = MOTIF_POPULATIONS[label]
    d = all_motifs[all_motifs.population == population].sort_values("effect_screen", ascending=False)
    fig = canvas(w, h, label)
    fig.text(.5, 1 - 3/h, population, ha="center", va="top", weight="bold", fontsize=7)
    ax = axes(fig, 50, 17, 4, 27)
    limit = np.ceil(all_motifs.effect_screen.abs().max()*20)/20 + .015
    ax.axvline(0, lw=.55, color=MUTED, zorder=1)
    ax.barh(np.arange(len(d)), d.effect_screen, color=np.where(d.effect_screen<0, TEAL, OCHRE),
            height=.66, zorder=2)
    yrows(ax, np.arange(len(d)), d.motif, (9.45, -.55))
    ax.set(xlim=(-limit,limit), xticks=[-.4,-.2,0,.2,.4], xlabel=EFFECT)
    return fig


def embryo_qc(label, w, h, metric, ylabel):
    fig = canvas(w, h, label)
    key(fig, GENO.items(), 41, 12)
    ax = axes(fig, 41, 23, 5, 21)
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
    labels = [f"{r.litter} {r.sex.lower()}" for r in embryos.iloc[::2].itertuples()]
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
    ax = axes(fig, 35, 23, 9, 27)
    d = read("S4D_fragment_profile.tsv")
    for litter, color, style in [("A", INK, "-"), ("B", "#777777", "--")]:
        group = d[d.litter == litter]
        # Bins below 50 bp are partial (litter A starts at 43 bp); show the profile from 50 bp.
        group = group[group.midpoint >= 50]
        ax.plot(group.midpoint, 100*group.fraction, ls=style, color=color, lw=1.0, label=f"Litter {litter}")
    fig.legend(handles=ax.lines, loc="center left", bbox_to_anchor=(35/w,1-12/h),
               ncol=2, handlelength=1.5, borderaxespad=0, borderpad=0)
    ax.set_yscale("log")
    for position, name in [(200, "mono"), (400, "di")]:
        ax.axvline(position, ls=":", lw=.6, color="#B0B0B0", zorder=0)
        ax.annotate(name, (position, .96), xycoords=ax.get_xaxis_transform(),
                    xytext=(2, 0), textcoords="offset points", va="top",
                    fontsize=6.7, color="#696969")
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
    ax = axes(fig, 64, 20, 26, 27)
    fig.text(.5, 1 - 3/h, "Dorsal CTCF", ha="center", va="top", weight="bold", fontsize=7)
    d = read("S4E_dorsal_CTCF.tsv")
    ys = [0,1,2,3,4.65,6.1]
    ax.axvline(0, color="#909090", lw=.55)
    for y, r in zip(ys, d.itertuples()):
        sex = r.label.split()[-1]
        interval(ax, y, r.effect, r.lo, r.hi, SEX.get(sex, TEAL),
                 marker="o" if sex in SEX else "D", size=4.3 if sex in SEX else 6.1)
        ax.text(1.04, y, f"{r.effect:.3f}".replace("-", "−"), va="center",
                transform=ax.get_yaxis_transform(), fontsize=6.5)
    yrows(ax, ys, list(d.label[:5])+["Depth + pseudotime\nmatched"], (7.15,-.7))
    ax.set(xlim=(-.4,.16), xticks=[-.4,-.2,0,.1], xlabel=EFFECT)
    return fig


# The data tables keep their original v3 panel column. Select by biological population.
MOTIF_POPULATIONS = {
    "4C": "RG1", "4D": "Dorsal IPC", "4E": "Cortical ExN",
    "4F": "RG2", "4G": "Ventral IPC", "4H": "MGE-CIN (Lhx6+)",
    "S4F": "MGE-pallidal (Lhx8+)",
}

PT_PER_MM = 72 / 25.4


def grid_row(labels, top, width, height):
    """Convert the 3 mm margin and gutter grid to native PDF points."""
    return {label: tuple(mm * PT_PER_MM for mm in (3 + i*(width+3), top, width, height))
            for i, label in enumerate(labels)}


MAIN = {
    **grid_row(("4A", "4B"), 3, 87, 60),
    **grid_row(("4C", "4D", "4E"), 66, 57, 50),
    **grid_row(("4F", "4G", "4H"), 119, 57, 50),
}
SUPP = {
    **grid_row(("S4A", "S4B", "S4C"), 3, 57, 50),
    **grid_row(("S4D", "S4E", "S4F"), 56, 57, 50),
}
QC = {"S4A":("fragments","Unique fragments per nucleus"),
      "S4B":("TSS","TSS enrichment"),
      "S4C":("FRiP","Fragments in peaks (%)")}


def make_panel(label, width, height):
    if label in QC:
        return embryo_qc(label,width,height,*QC[label])
    plots = {"4A":volcano, "4B":counts, "S4D":lengths, "S4E":pair_forest}
    return plots.get(label,motif)(label,width,height)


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
    for label,(_,_,w,h) in MAIN.items():
        fig = make_panel(label,w,h)
        for ext in ["pdf","svg"]:
            fig.savefig(PANELS / f"{label}.{ext}",format=ext)
        plt.close(fig)
    assemble("Figure_4_v5", MAIN, 183 * PT_PER_MM, 172 * PT_PER_MM)
    print("Exported eight Figure 4 panel pairs and the assembled page.")
