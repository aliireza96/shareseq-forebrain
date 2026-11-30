"""Draw the study design and data panels at their final thesis dimensions."""
import argparse
import csv
from collections import defaultdict

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from figure_grid import ROOT, size_inches
from palette import GENOTYPE, SEX

mpl.rcParams.update({
    "font.family": "Arial", "font.size": 6.5, "pdf.fonttype": 42, "svg.fonttype": "none",
    "axes.linewidth": .6, "axes.spines.top": False, "axes.spines.right": False,
    "xtick.major.width": .55, "ytick.major.width": .55, "xtick.major.size": 2,
    "ytick.major.size": 2, "mathtext.fontset": "custom", "mathtext.it": "Arial:italic",
    "mathtext.rm": "Arial", "svg.hashsalt": "chapter2-main",
})


def rows(name):
    with (ROOT / "data" / name).open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def bulk(fig):
    ax = fig.add_axes([.24, .13, .73, .76])
    groups = defaultdict(list)
    for r in rows("1B_bulk_vst.tsv"):
        groups[r["sample"][0]].append((r["sample"], float(r["vst"])))
    for i, (key, name) in enumerate([("C", "Control"), ("H", "Het")]):
        animals, values = zip(*groups[key])
        # Separate the two closest control observations horizontally at print size.
        dodge = {"C1": -.053, "C4": .053}
        positions = [i + dodge.get(animal, 0) for animal in animals]
        ax.hlines(np.mean(values), i - .205, i + .205, color="#424242", lw=.85)
        ax.scatter(positions, values, s=14, facecolor=GENOTYPE[name],
                   edgecolor="none", zorder=3)
    ax.plot([0,0,1,1], [13.065,13.09,13.09,13.065], color="#4B4B4B", lw=.55)
    ax.text(.5,13.12,"−24%, FDR 0.013", ha="center", va="bottom", size=6.5)
    ax.set(xlim=(-.44,1.44), ylim=(12.14,13.25), xticks=[0,1],
           xticklabels=["Control","Het"], yticks=np.arange(12.2,13.21,.2),
           ylabel=r"$\it{Ctcf}$ expression (VST)")
    ax.tick_params(axis="x",length=0)


# Original point colours; anchors leave the densest part of each cluster visible.
ATLAS = {
    "SPN": ("#dc7ec0", (-5.7, 5.3)), "MGE-CIN (Lhx6+)": ("#956cb4", (-.8, 6.8)),
    "MGE-pallidal (Lhx8+)": ("#8c613c", (-6.45, 2.5)),
    "Cortical ExN": ("#6acc64", (-5.45,-5.98)), "Ventral IPC": ("#d65f5f",(-.2,3.15)),
    "RG2": ("#a1c9f4",(5.65,4.05)), "RG1": ("#4878b0",(6.15,-2.0)),
    "Dorsal IPC": ("#ee854a",(1.15,-5.32)), "Cajal-Retzius": ("#797979",(-7.4,-1.25)),
}


def atlas(fig):
    rr = rows("1C_atlas.tsv")
    xy = np.array([(float(r["umap1"]),float(r["umap2"])) for r in rr])
    ax = fig.add_axes([.082,.11,.903,.835])
    labels = np.array([r["umap_label"] for r in rr])
    ax.scatter(*xy.T, c=[ATLAS[k][0] for k in labels], s=1.8, linewidths=0, alpha=.85)
    for name,(color,pos) in ATLAS.items():
        center = np.median(xy[labels == name],axis=0)
        ax.annotate(name.split(" (")[0], center, xytext=pos, ha="center", va="center",
                    size=6.2, color="#242424",
                    bbox=dict(boxstyle="round,pad=.16", fc="white", ec=color, lw=.45),
                    arrowprops=dict(arrowstyle="-", lw=.65, color=color, shrinkA=0, shrinkB=0))
    ax.set(xlim=(-9.65,8.25),ylim=(-8.0,8.2),xlabel="UMAP 1",ylabel="UMAP 2",
           xticks=[],yticks=[],aspect="equal")
    ax.xaxis.labelpad = ax.yaxis.labelpad = 2


def composition(fig):
    rr = {(r["sex"],r["label"]):r for r in rows("1D_composition.tsv")}
    names = ["RG1","Dorsal IPC","Cortical ExN","Cajal-Retzius","RG2","Ventral IPC",
             "SPN","MGE-CIN (Lhx6+)","MGE-pallidal (Lhx8+)"]
    y = [0,1,2,3,4.6,5.6,6.6,7.6,8.6]
    for i,(sex, color) in enumerate(SEX.items()):
        ax = fig.add_axes([.29 + i*.362,.14,.335,.76])
        ax.spines["left"].set_visible(False)
        ax.axvline(0,color="#808080",lw=.55,zorder=0)
        for pos,label in zip(y,names):
            row = rr[sex,label]
            v = float(row["delta_pp"])
            ax.barh(pos,v,height=.62,color=color)
            if row["sig"] == "TRUE":
                ax.text(v+np.sign(v)*.28,pos,"*",va="center_baseline",
                        ha="left" if v>0 else "right",color=color,weight="bold",size=8)
        ax.set(xlim=(-7.4,7.4),ylim=(9.23,-.63),xticks=[-6,-3,0,3,6],
               yticks=y,yticklabels=names if i==0 else [])
        ax.tick_params(axis="y",length=0,pad=2,labelsize=6.1)
        ax.set_title(sex,size=7,pad=3)
        if not i:
            for a,b,name in [(-.42,3.42,"Dorsal"),(4.18,9.02,"Ventral")]:
                ax.plot([-.747,-.747],[a,b],transform=ax.get_yaxis_transform(),
                        clip_on=False,color="#929292",lw=.55)
                ax.text(-.79,(a+b)/2,name,transform=ax.get_yaxis_transform(),
                        ha="center",va="center",rotation=90,size=6.1)
    fig.text(.62,.044,"Difference in fraction (percentage points, Het minus Control)",
             ha="center",fontsize=6.25)


def main():
    (ROOT / "panels").mkdir(exist_ok=True)
    plots = {"1B":bulk, "1C":atlas, "1D":composition}
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("panels",nargs="*")
    for key in parser.parse_args().panels or plots:
        fig=plt.figure(figsize=size_inches(key))
        plots[key](fig)
        for ext in ("pdf","svg"):
            fig.savefig(ROOT / "panels" / f"{key}.{ext}",metadata={"Creator":"Chapter 2 figure scripts"})
        plt.close(fig)


if __name__ == "__main__":
    main()
