"""Draw the A/B-only Figure 2 and S2 panels from the exported tables."""
from collections import defaultdict
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import numpy as np
from scipy.stats import gaussian_kde
from panel_data import DATA, FIG, TYPES, SEXES, LITTERS, read, write

mpl.rcParams.update({"font.family":"Arial","font.size":8.5,"axes.linewidth":.65,"pdf.fonttype":42,
                     "svg.fonttype":"none","text.color":"#222222","axes.labelcolor":"#222222",
                     "xtick.color":"#333333","ytick.color":"#333333","axes.labelsize":8.5})
P=FIG/"panels"
SEX={"Female":"#DE2D7F","Male":"#2B8CBE"}
GEN={"Control":"#01665E","Het":"#8C510A"}
STAGES={"Radial glia":"#443878","Cycling / IPC":"#368bb9","Transitional":"#609959","Neuron":"#D29B3F"}
EL=LinearSegmentedColormap.from_list("position",["#01665e","#54aaa2","#f3f0e8","#dcb26a","#8c510a"])
CT=["RG1","Dorsal IPC","Cortical ExN","RG2","Ventral IPC","SPN","MGE-CIN"]
Y=np.array([7.65,6.7,5.75,4.3,3.35,2.4,.95])
def save(fig,key):
    for ext in ("pdf","svg"):
        fig.savefig(P/f"{key}.{ext}",facecolor="white")
    plt.close(fig)
def plain(ax):
    ax.spines[["right","top"]].set_visible(False)
    ax.tick_params(length=2.6,width=.55)
def swatches(colors):
    return [Patch(facecolor=v,label=k) for k,v in colors.items()]

def maps():
    data=read(DATA/"2A_reference_maps.tsv.gz")
    fig,axes=plt.subplots(1,3,figsize=(7.35,1.98))
    fig.subplots_adjust(left=.025,right=.98,top=.85,bottom=.18,wspace=.14)
    for ax,lin,head in zip(axes,["dorsal","LGE","MGE"],["Dorsal cortex · Di Bella","LGE · Mayer","MGE · Mayer"]):
        sub=[r for r in data if r["lineage"]==lin]
        xy=np.array([(float(r["x"]),float(r["y"])) for r in sub]); stage=np.array([r["stage"] for r in sub])
        order=np.random.default_rng(2).permutation(len(sub))
        ax.scatter(*xy[order].T,c=[STAGES[s] for s in stage[order]],s=.9,linewidths=0,alpha=.8)
        for root in (["Radial glia"] if lin=="dorsal" else ["Cycling / IPC"] if lin=="MGE" else ["Radial glia","Cycling / IPC"]):
            center=np.median(xy[stage==root],axis=0)
            ax.scatter(*center,marker="*",facecolor="white",edgecolor="#222222",linewidth=.8,s=55,zorder=4)
        ax.set_aspect("equal");ax.axis("off");ax.set_title(head,fontsize=9,pad=2)
    labels=swatches(STAGES)+[Line2D([],[],marker="*",ms=8,mfc="white",mec="#222",lw=0,label="Root population")]
    fig.legend(handles=labels,loc="lower center",ncol=5,frameon=False,fontsize=7.8,handlelength=1,handletextpad=.4,columnspacing=1.1)
    save(fig,"S2A_reference_maps")


if __name__ == "__main__":
    maps()
