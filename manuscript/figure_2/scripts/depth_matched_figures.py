"""Figure 2 and S2 artwork, matched estimates, display samples and density curves."""
import csv
import gzip
from collections import defaultdict
from pathlib import Path

import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from scipy.stats import gaussian_kde
from reference_maps import EL, SEX, GEN, save, plain
from panel_data import DATA, FIG, TYPES, LITTERS, SEXES, read, write

MAIN_DENSITIES = ("RG1", "Dorsal IPC")
SUPPLEMENT_DENSITIES = ("Cortical ExN", "Ventral IPC", "MGE-CIN (Lhx6+)")

def matched_weights(depth):
    """Give each depth bin identical total weight in both genotypes."""
    edges = np.unique(np.quantile(np.concatenate(depth),np.linspace(0,1,6)))[1:-1]
    bins = [np.searchsorted(edges, values) for values in depth]
    numbers = [np.bincount(b,minlength=len(edges)+1) for b in bins]
    common = np.minimum(*numbers)
    weights = [common[b]/n[b] for b,n in zip(bins,numbers)]
    for b,w in zip(bins,weights):
        assert np.allclose(np.bincount(b,weights=w,minlength=len(common)),common)
    return weights, bins

def weighted_median(x,w):
    order=np.argsort(x)
    x,w=x[order],w[order]
    keep=w>0
    x,w=x[keep],w[keep]
    c=np.cumsum(w)
    return np.interp(w.sum()/2,c-w/2,x)

def estimates():
    qc = {r["barcode"]:int(r["umi"]) for r in read(FIG.parent/"figure_1/data/nucleus_qc.tsv")}
    groups = defaultdict(list)
    centers = {}
    for r in read(DATA/"AB_projection.tsv.gz"):
        key = r["telen_label"], r["litter"]
        center = float(r["ctrl_med"])
        assert centers.setdefault(key, center) == center
        assert np.isclose(float(r["pt_raw"]) - center, float(r["pt_adj"]))
        groups[r["telen_label"],r["sex"],r["litter"],r["zygosity"]].append((r["cell"],float(r["pt_raw"]),qc[r["cell"]]))
    curves, detail = [], []
    for pop in TYPES:
        dists = {}
        for sex in SEXES:
            for litter in LITTERS:
                arms = [groups[pop,sex,litter,g] for g in GEN]
                times = [np.array([r[1] for r in a]) for a in arms]
                depths = [np.array([r[2] for r in a]) for a in arms]
                weights,bins = matched_weights(depths)
                center = centers[pop,litter]
                assert np.isclose(weights[0].sum(), weights[1].sum())
                matched_center = weighted_median(times[0], weights[0])
                for a,(g,rows) in enumerate(zip(GEN,arms)):
                    w=weights[a]
                    for i,(bc,t,depth) in enumerate(rows):
                        detail.append(dict(cell=bc,population=pop,sex=sex,litter=litter,genotype=g,umi=depth,
                            depth_bin=bins[a][i]+1,weight=w[i],position=t,matched_control_median=matched_center,conference_control_median=center,centered_position=t-center))
                    active=w>0
                    centered = times[a]-center
                    dists[sex,litter,g] = (centered[active], w[active])
        if pop not in MAIN_DENSITIES + SUPPLEMENT_DENSITIES:
            continue
        x=np.concatenate([a for a,w in dists.values()])
        w=np.concatenate([w for a,w in dists.values()])
        w=w/w.sum()
        bw=np.sqrt(np.average((x-np.average(x,weights=w))**2,weights=w))*(1/(w@w))**(-.2)
        grid=np.linspace(x.min()-4*bw,x.max()+4*bw,420)
        for sex in SEXES:
            for g in GEN:
                values, weights = (np.concatenate(part) for part in zip(*(dists[sex,lit,g] for lit in LITTERS)))
                sd=np.sqrt(np.cov(values,aweights=weights))
                y=gaussian_kde(values,weights=weights,bw_method=bw/sd)(grid)
                assert abs(np.trapezoid(y,grid)-1)<.0002
                curves.extend(dict(population=pop,sex=sex,genotype=g,position=t,density=v,bandwidth=bw) for t,v in zip(grid,y))
    assert len(detail)==7831 and len({r["cell"] for r in detail})==7831
    write("2C_S2C_matched_densities.tsv",curves)
    with gzip.open(DATA/"2B_matching_weights.tsv.gz","wt") as f:
        writer=csv.DictWriter(f,fieldnames=list(detail[0]),delimiter="\t",lineterminator="\n")
        writer.writeheader();writer.writerows(detail)
    return curves

def maps():
    atlas={r["barcode"]:r for r in read(FIG.parent/"figure_1/data/1C_atlas.tsv")}
    pts=read(DATA/"2B_projection_map.tsv")
    assert len(pts)==8593 and {r["cell"] for r in pts}==set(atlas)
    groups=defaultdict(list)
    for r in pts:
        m=atlas[r["cell"]]
        assert np.allclose([float(r["x"]),float(r["y"])],[float(m["umap1"]),float(m["umap2"])])
        groups[m["litter"],m["sex"],m["zygosity"]].append(r)
    assert set(groups)=={(l,s,g) for l in LITTERS for s in SEXES for g in GEN}
    rng=np.random.default_rng(42)
    write("2A_display_nuclei.tsv",[dict(**r,litter=l,sex=s,genotype=g) for (l,s,g),a in groups.items() for r in a])
    fig,axes=plt.subplots(2,2,sharex=True,sharey=True,figsize=(4.1,3.65))
    fig.subplots_adjust(left=.12,right=.985,top=.9,bottom=.16,wspace=.035,hspace=.04)
    limits=[(min(float(r[k]) for r in pts)-.3,max(float(r[k]) for r in pts)+.3) for k in ("x","y")]
    for i,s in enumerate(SEXES):
        for j,g in enumerate(GEN):
            ax=axes[i,j]
            sub=groups[LITTERS[0],s,g]+groups[LITTERS[1],s,g]
            sub=[sub[k] for k in rng.permutation(len(sub))]
            for projected in (False,True):
                cells=[a for a in sub if bool(a["percentile"])==projected]
                config=dict(c=[float(a["percentile"]) for a in cells],cmap=EL,vmin=0,vmax=100) if projected else dict(c="#bdbdbd")
                plot=ax.scatter([float(a["x"]) for a in cells],[float(a["y"]) for a in cells],s=2.15,lw=0,**config)
            ax.set(xlim=limits[0],ylim=limits[1],aspect="equal",xticks=[],yticks=[])
            for spine in ax.spines.values():spine.set_visible(False)
            if i==0:ax.set_title(g,color=GEN[g],fontsize=10,weight="bold")
            if j==0:ax.set_ylabel(s,color=SEX[s],fontsize=10,weight="bold")
    cax=fig.add_axes([.26,.10,.56,.025])
    cb=fig.colorbar(plot,cax=cax,orientation="horizontal",ticks=[0,50,100])
    cb.ax.set_xticklabels(["0 · early","50","100 · late"]);cb.ax.tick_params(labelsize=7.5,length=2)
    fig.text(.54,.012,"Position on reference (percentile)",ha="center",fontsize=8.3)
    save(fig,"2A_four_UMAPs")

def plot_curves(ax, group, sex):
    ax.axvline(0, color="#888888", lw=.65, ls=":")
    for genotype, color in GEN.items():
        curve = [r for r in group if r["sex"] == sex and r["genotype"] == genotype]
        x = [r["position"] for r in curve]
        y = [r["density"] for r in curve]
        ax.fill_between(x, y, color=color, lw=0, alpha=.13)
        ax.plot(x, y, color=color, lw=1.15)


def supplementary_densities(rows):
    fig, axes = plt.subplots(2, 3, figsize=(7.25, 2.55), sharex="col", sharey="col")
    fig.subplots_adjust(left=.105, right=.985, bottom=.255, top=.865,
                        wspace=.36, hspace=.17)
    for col, population in enumerate(SUPPLEMENT_DENSITIES):
        group = [r for r in rows if r["population"] == population]
        axes[0, col].set_title(population, fontsize=9.3, weight="bold", pad=4)
        for row, sex in enumerate(SEXES):
            ax = axes[row, col]
            plot_curves(ax, group, sex)
            plain(ax)
            ax.tick_params(labelsize=7.4, length=2, pad=2, bottom=row == 1)
            ax.xaxis.set_major_locator(mpl.ticker.MaxNLocator(nbins=4, integer=True))
            ax.yaxis.set_major_locator(mpl.ticker.MaxNLocator(nbins=2, prune="upper"))
            if col == 0:
                ax.text(-.24, .5, sex, transform=ax.transAxes, rotation=90,
                        ha="center", va="center", fontsize=8.4, weight="bold", color=SEX[sex])
        axes[0, col].set_ylim(0, max(r["density"] for r in group) * 1.09)
    fig.text(.015, .555, "Density", rotation=90, va="center", fontsize=8)
    fig.text(.54, .118, "Pseudotime relative to the within-litter Control median",
             ha="center", fontsize=8.2)
    handles = [Line2D([], [], color=c, lw=1.6, label=g) for g, c in GEN.items()]
    fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(.54, -.002),
               ncol=2, frameon=False, fontsize=8)
    save(fig, "S2C_population_densities")


def density(rows,pops,key):
    # Each population is a pair of small multiples with common axes across sexes.
    fig=plt.figure(figsize=(3.50*len(pops),1.57))
    for j,pop in enumerate(pops):
        group=[r for r in rows if r["population"]==pop]
        width=1/len(pops)
        fig.text((j+.53)*width,.975,pop,ha="center",va="top",fontsize=9.2,fontweight="bold")
        base=None
        for i,sex in enumerate(SEXES):
            ax=fig.add_axes([(j+.135+i*.415)*width,.32,.375*width,.42],sharex=base,sharey=base)
            if base is None: base=ax
            plot_curves(ax, group, sex)
            plain(ax);ax.set_title(sex,fontsize=7.5,pad=1.5);ax.set_ylim(bottom=0)
            ax.tick_params(labelsize=6.8,length=2,pad=1.6)
            ax.yaxis.set_major_locator(mpl.ticker.MaxNLocator(nbins=2))
            ax.xaxis.set_major_locator(mpl.ticker.MaxNLocator(nbins=4,integer=True))
            if i:ax.tick_params(labelleft=False)
            elif j==0:ax.set_ylabel("Density",fontsize=7.6,labelpad=2)
    fig.text(.5,.115,"Pseudotime relative to the within-litter Control median",ha="center",fontsize=7.7)
    fig.legend(handles=[Line2D([],[],color=c,lw=1.5,label=g) for g,c in GEN.items()],
               loc="lower center",bbox_to_anchor=(.5,-.035),ncol=2,frameon=False,fontsize=7.4)
    save(fig,key)

if __name__=="__main__":
    curves=estimates()
    maps()
    density(curves, MAIN_DENSITIES, "2C_dorsal_examples")
    supplementary_densities(curves)
