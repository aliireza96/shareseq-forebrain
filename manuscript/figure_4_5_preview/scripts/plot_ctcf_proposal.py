"""Assemble the Figure 4 proposal and its supplement from measured tracks and mm10 gene models."""
from io import BytesIO
from pathlib import Path
import runpy
import subprocess
import sys
from textwrap import fill

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle
from matplotlib.ticker import MaxNLocator
import numpy as np
import pandas as pd
from pypdf import PdfReader, PdfWriter, Transformation

from reference_palette import GENOMIC

ROOT=Path(__file__).resolve().parents[1]
T=ROOT/"tables"
P=T/"proposal"
PROJECT=ROOT.parents[1]
def read(path):
    return pd.read_csv(path,sep="\t")
def coordinates(df):
    x=df.feature.str.extract(r"(chr[^:]+):(\d+)-(\d+)")
    return df.assign(chr=x[0],left=x[1].astype(int)-1,right=x[2].astype(int))

primary=coordinates(read(T/"all_CTCF_peaks_annotated.tsv.gz"))
independent=coordinates(read(T/"motif_regions/motif_region_results.tsv.gz"))
sites=pd.concat([primary,independent],ignore_index=True).set_index("site")
public=PROJECT/"public_3Dgenome_4DN/yu_2024_forebrain"
alt=pd.read_csv(public/"GSE200114_e14.5_FB_CTCT_ChIP_replicated_peaks.narrowPeak.gz",sep="\t",header=None,usecols=[0,1,2],names=["chr","left","right"])
effects=read(P/"locus_effects.tsv")
reference_ticks=read(P/"motif_ticks.tsv")
motif_ticks=read(T/"motif_regions/motif_positions.tsv.gz")
motif_ticks=motif_ticks.assign(left=motif_ticks.start-1,right=motif_ticks.end)
ticks=pd.concat([reference_ticks[~reference_ticks.site.isin(motif_ticks.site)],motif_ticks],ignore_index=True)
exons=read(P/"gene_exons.tsv")
weights=read(T/"reference_track_weights.tsv.gz").query("factor_for_CPM>0")
libs=read(T/"reference_depth_balance.tsv.gz").drop_duplicates("population").set_index("population").target_lib
frag=PROJECT/"study/downstream/results/atac/fragments/09_relaxed_run2_all_rna.fragments.tsv.gz"
colors={"Control":"#397f79","Het":"#aa6b32"}
INK="#262831"; MODEL="#354d69"; VIOLET="#78618c"; OTHER="#949ca7"
SITE_BAND = "#dce3ee"
SITE_POINTER = "#435578"
CHIP_LABEL = "CTCF ChIP-seq\nYu et al., 2025"
neighbour_genes = {"4932412D23Rik", "A330033J07Rik", "Mrps27"}
plt.rcParams.update({"font.family":"Arial","font.size":8,"pdf.fonttype":42,"axes.linewidth":.6,"text.color":INK,
                     "axes.spines.top":False,"axes.spines.right":False,"xtick.major.width":.55,"ytick.major.size":0})

class Page:
    def __init__(self,height):
        self.w=7.65; self.h=height; self.fig=plt.figure(figsize=(self.w,self.h)); self.embeds=[]
    def ax(self,x,y,w,h):
        return self.fig.add_axes([x/self.w,1-(y+h)/self.h,w/self.w,h/self.h])
    def text(self,x,y,text,**kw):
        return self.fig.text(x/self.w,1-y/self.h,text,va="top",**kw)
    def title(self,x,y,letter,heading):
        self.text(x,y-.01,letter,size=12,weight="bold")
        self.text(x+.24,y,heading,size=9.8,weight="bold")
    def embed(self,path,x,y,width):
        self.embeds.append((path,x,y,width))
    def save(self,path):
        b=BytesIO();self.fig.savefig(b,format="pdf");plt.close(self.fig)
        w=PdfWriter();page=w.add_page(PdfReader(b).pages[0])
        for src,x,y,width in self.embeds:
            pdf=PdfReader(src).pages[0];k=width*72/float(pdf.mediabox.width)
            page.merge_transformed_page(pdf,Transformation().scale(k).translate(x*72,(self.h-y)*72-float(pdf.mediabox.height)*k))
        with path.open("wb") as f:w.write(f)

def intersections(df,chrom,left,right):
    return df[(df.chr==chrom)&(df.left<right)&(df.right>left)]

def regional_fragments(chrom,lo,hi,pop="Pooled"):
    raw=subprocess.check_output(["tabix",str(frag),f"{chrom}:{lo+1}-{hi}"])
    data=pd.read_csv(BytesIO(raw),sep="\t",header=None,usecols=[1,2,3],names=["left","right","cell"]).merge(weights,on="cell")
    if pop!="Pooled":
        data=data[data.population==pop].copy()
        data["factor_for_CPM"]*=libs.sum()/libs[pop]
    return data

def binned_coverage(fragments,lo,hi,bin_width):
    assert (hi-lo)%bin_width==0
    delta=np.zeros(hi-lo+1)
    np.add.at(delta,np.maximum(fragments.left,lo)-lo,fragments.factor_for_CPM)
    np.add.at(delta,np.minimum(fragments.right,hi)-lo,-fragments.factor_for_CPM)
    return np.maximum(0,np.cumsum(delta[:-1]).reshape(-1,bin_width).mean(axis=1))

def profile(site,pop):
    r=sites.loc[site]; mid=(r.left+r.right)//2; lo=(mid//100)*100-2000; hi=lo+4000
    if "--from-fragments" not in sys.argv and site == "M_chr13_48260750_48261050" and pop == "Pooled":
        bins = read(P / "Id4_25bp.tsv")
        assert np.array_equal(bins.start0, np.arange(lo, hi, 25))
        return r, lo, hi, {g: bins[g].to_numpy() for g in colors}, {g: r["raw_cells_" + g] for g in colors}, r.log2_ATAC
    data=regional_fragments(r.chr,lo,hi,pop)
    shifts=effects[(effects.site==site)&(effects.population==pop)]
    shift=r.log2_ATAC if pop=="Pooled" else shifts.celltype_ATAC_log2.item()
    tracks={}; n={}
    for arm in colors:
        ls=data[data["gt"]==arm]
        hits=ls[(ls.left<r.right)&(ls.right>r.left)]
        n[arm]=hits.cell.nunique()
        expected=r["raw_cells_"+arm] if pop=="Pooled" else shifts["cells_"+arm].item()
        assert n[arm]==expected,(site,arm,n,expected)
        tracks[arm]=binned_coverage(ls,lo,hi,25)
    return r,lo,hi,tracks,n,shift

def zoom(pg,x,y,w,title,site,pop,fixed_y=None):
    r,lo,hi,tracks,n,shift=profile(site,pop)
    if title:
        pg.text(x,y,title,size=7.2,weight="bold")
    ceiling=fixed_y or max(5,5*int(np.ceil(max(map(max,tracks.values()))/5)))
    pg.text(x+w,y,f"0–{ceiling} CPM",ha="right",size=6.6,color="#60656a")
    for i,(arm,c) in enumerate(colors.items()):
        yy=y+.16+i*.28
        ax=pg.ax(x,yy,w,.255)
        ax.set(xlim=(lo,hi),ylim=(0,ceiling))
        ax.axis("off")
        ax.axvspan(r.left,r.right,facecolor=SITE_BAND,lw=0,zorder=0)
        ax.stairs(tracks[arm],np.arange(lo,hi+1,25),fill=True,color=c,lw=.45)
        ax.hlines(0,lo,hi,color="#a7abae",lw=.5,clip_on=False)
        pg.text(x-.055,yy+.095,arm,ha="right",size=7,weight="bold",color=c)
    chip=pg.ax(x,y+.814,w,.092);chip.set(xlim=(lo,hi),ylim=(0,1));chip.axis("off")
    # Display the union of both WT call sets; the bar denotes the actual reference intervals.
    bars=pd.concat([intersections(primary,r.chr,lo,hi)[["left","right"]],intersections(alt,r.chr,lo,hi)[["left","right"]]])
    for z in bars.itertuples():
        chip.add_patch(Rectangle((z.left,.14),z.right-z.left,.76,color=INK,lw=0))
    pg.text(x-.065,y+.767,CHIP_LABEL,ha="right",size=6.7,linespacing=1.12)
    ax=pg.ax(x,y+1.025,w,.092);ax.set(xlim=(lo,hi),ylim=(0,1));ax.axis("off")
    for t in ticks[ticks.site==site].itertuples():
        ax.vlines((t.left+t.right)/2,.06,.94,color=VIOLET,lw=1.7)
    pg.text(x-.065,y+1.023,"Motif",ha="right",size=6.7)
    ax=pg.ax(x,y+1.216,w,.023);ax.set(xlim=(lo,hi),ylim=(0,1));ax.axis("off");ax.hlines(.8,lo,hi,color="#93949b",lw=.5)
    for v in np.arange(np.ceil((lo+260)/1000)*1000,hi-200,1000):
        ax.vlines(v,.05,.8,color="#93949b",lw=.5)
        pg.text(x+w*(v-lo)/(hi-lo),y+1.253,f"{v/1e6:.3f}",ha="center",size=6.25)
    pg.text(x-.055,y+1.253,r.chr+" (Mb)",ha="right",size=6.1)
    return lo,hi

def gene_model(ax,d,y,lo,hi,color=MODEL,body=.24):
    start=d.left.min();end=d.right.max();l=max(start,lo);h=min(end,hi)
    if l>=h:return
    ax.hlines(y,l,h,color=color,lw=.62)
    step=(hi-lo)/18
    arrow=">" if d.strand.iloc[0]=="+" else "<"
    for at in np.arange(l+step*.55,h,step):
        ax.plot(at,y,marker=arrow,ms=2.1,color=color,mew=.45)
    for row in d.itertuples():
        ax.add_patch(Rectangle((row.left,y-body/2),row.right-row.left,body,facecolor=color,lw=0))
    for endpt in [start,end]:
        if lo<=endpt<=hi:ax.vlines(endpt,y-body*.68,y+body*.68,color=color,lw=.7)

def gene_overview(pg,x,y,w,genes,focus,link=None):
    # Full genomic extent from the outermost annotated ends of all transcripts,
    # including adjacent genes shown in the overview.
    groups=[exons[exons.gene==g] for g in genes]
    fs=[sites.loc[k] for k in focus]; chr_=groups[0].chr.iloc[0]
    left=min([d.left.min() for d in groups]+[r.left for r in fs]);right=max([d.right.max() for d in groups]+[r.right for r in fs])
    if link is not None: left=min(left,link.start1,link.start2);right=max(right,link.end1,link.end2)
    pad=max(100,(right-left)*.023);lo=left-pad;hi=right+pad
    ht=.155*len(genes)+(.20 if link is not None else 0)+.08
    ax=pg.ax(x,y,w,ht)
    ax.set(xlim=(lo,hi),ylim=(0,ht))
    ax.axis("off")
    for r in fs:
        ax.axvspan(r.left,r.right,facecolor=SITE_BAND,lw=0,zorder=0)
        ax.plot((r.left+r.right)/2,ht-.014,marker="v",ms=3.5,color=SITE_POINTER,mew=0)
    for idx,(gene,d) in enumerate(zip(genes,groups)):
        yy=ht-.065-.15*idx-(.16 if link is not None else 0)
        col=OTHER if gene in neighbour_genes else MODEL
        gene_model(ax,d,yy,lo,hi,color=col,body=.068)
        pg.text(x-.065,y+ht-yy-.044,gene,ha="right",size=6.75,fontstyle="italic",color=col)
    if link is not None:
        a=(link.start1+link.end1)/2;b=(link.start2+link.end2)/2
        base=ht-.14
        ax.plot(np.linspace(a,b,100),base+.12*np.sin(np.linspace(0,np.pi,100)),color=VIOLET,lw=1.2)
        for l,h in [(link.start1,link.end1),(link.start2,link.end2)]:
            ax.add_patch(Rectangle((l,base-.014),h-l,.035,color=VIOLET,lw=0))
    ax=pg.ax(x,y+ht+.015,w,.035)
    ax.set(xlim=(lo,hi),ylim=(0,1))
    ax.axis("off")
    ax.hlines(.7,left,right,lw=.5,color="#9b9ea4")
    for pos,align in [(left,"left"),(right,"right")]:
        ax.vlines(pos,.02,.95,lw=.55,color="#868990")
        pg.text(x+w*(pos-lo)/(hi-lo),y+ht+.063,f"{pos/1e6:.3f}",ha=align,size=6.2)
    pg.text(x+w*.5,y+ht+.063,chr_+" (Mb)",ha="center",size=6.2)
    return y+ht+.17

def site_bars(pg):
    pg.title(3.82,.10,"B","CTCF motif accessibility in SHARE-seq")
    measured=independent[independent.scope.eq("Measurable")].copy()
    feature=measured.annotation
    measured["genomic_class"]=np.select(
        [feature.str.startswith("Promoter"), feature.str.startswith("Intron"), feature.str.contains("Intergenic"),
         feature.str.contains(r"UTR|^Exon"), feature.str.startswith("Downstream")],
        ["Promoter","Intron","Intergenic","Exon / UTR","Downstream"], default="")
    assert measured.genomic_class.ne("").all()
    directions=["Lower in Het","Higher in Het"]
    counts=pd.crosstab(measured.direction,measured.genomic_class)
    counts.rename_axis(columns=None).to_csv(P/"motif_regions_by_genomic_feature.tsv",sep="\t")
    pg.text(4.06,.38,f"Litter A females  ·  {len(measured):,} regions measured",size=7.4)
    ax=pg.ax(4.88,.72,2.43,.90)
    for y,group in zip([1,0],directions):
        left=0
        for key,color in GENOMIC.items():
            val=counts.loc[group,key]
            ax.barh(y,val,left=left,height=.52,color=color)
            left+=val
        ax.text(left+30,y,f"{left:,}",weight="bold",va="center",size=8)
    ax.set(xlim=(0,1260),ylim=(-.55,1.55),yticks=[1,0],yticklabels=directions,
           xticks=[0,500,1000],xlabel="Number of motif-containing regions")
    ax.spines["left"].set_visible(False)
    ax.tick_params(labelsize=7.4)
    handles=[Patch(facecolor=col,label=k) for k,col in GENOMIC.items() if counts.loc[directions,k].sum()>0]
    ax.legend(handles=handles,loc="upper left",bbox_to_anchor=(-.35,-.52),ncol=3,frameon=False,
              fontsize=7,handlelength=.83,handletextpad=.35,columnspacing=.9)

def promoter_terms(pg,y):
    go=read(T/"motif_regions/promoter_GO_BP.tsv.gz")
    selected=(go.sort_values(["p","GO"]).groupby("direction",sort=False)
              .head(3).sort_values(["direction","p","GO"]).reset_index(drop=True))
    signs=selected.direction.map({"Higher in Het":1,"Lower in Het":-1})
    assert signs.notna().all() and selected.fold.ge(1).all()
    selected["signed_log2_enrichment"]=signs*np.log2(selected.fold)
    selected["nominal_significant"]=selected.p.lt(.05)
    selected.to_csv(P/"4C_plotted_terms.tsv",sep="\t",index=False)

    pg.title(.13,y,"C","GO enrichment at CTCF motif-containing promoters")
    ax=pg.ax(2.22,y+.64,1.65,1.65)
    arm_colors={"Higher in Het":"#a86933","Lower in Het":"#5c5981"}
    for i,r in enumerate(selected.itertuples()):
        level=5-i+(.24 if i<3 else 0)
        ax.text(-.055,level,fill(r.term, 31),transform=ax.get_yaxis_transform(),
                ha="right",va="center",fontsize=7.1,linespacing=1.0)
        col=arm_colors[r.direction]
        score=r.signed_log2_enrichment
        ax.hlines(level,0,score,color=col,lw=1.3)
        ax.plot(score,level,"o",ms=5.6,mec=col,mfc=col if r.nominal_significant else "white",mew=1.0)
    limit=max(1.25,np.ceil(selected.signed_log2_enrichment.abs().max()*4)/4)
    ax.set(xlim=(-limit,limit),ylim=(-.40,5.64),yticks=[],xticks=[-1,-.5,0,.5,1],
           xticklabels=["−1","−0.5","0","0.5","1"],xlabel=r"Signed $\log_2$ fold enrichment")
    ax.spines["left"].set_visible(False)
    ax.axvline(0,color="#73767b",lw=.9,zorder=0)
    ax.tick_params(axis="x",labelsize=7)
    ax.xaxis.label.set_size(7.4)
    for side,label in [(.25,"Lower in Het"),(.75,"Higher in Het")]:
        ax.text(side,1.04,label,transform=ax.transAxes,ha="center",va="bottom",
                size=7.2,color=arm_colors[label],weight="bold")
    key=[Line2D([],[],marker="o",lw=0,mec=INK,mfc=face,ms=5.1,label=label)
         for face,label in [(INK,"Nominal P < 0.05"),("white","P ≥ 0.05")]]
    ax.legend(handles=key,loc="lower right",bbox_to_anchor=(1.02,1.16),ncol=2,
              frameon=False,fontsize=7,columnspacing=.9,handletextpad=.22,handlelength=1,borderaxespad=0)

def contact_locus(pg,y,letter,title,genes,site_ids,pop,link,track_name):
    focus=sites.loc[site_ids].copy()
    chrom=focus.chr.iloc[0]
    assert focus.chr.eq(chrom).all()
    assert link.start1 < focus.iloc[0].right and focus.iloc[0].left < link.end1
    assert link.start2 < focus.iloc[1].right and focus.iloc[1].left < link.end2
    if pop=="Pooled":
        estimates=focus[["log2_ATAC","raw_cells_Control","raw_cells_Het"]].copy()
        estimates.columns=["effect","Control","Het"]
    else:
        by_pop=effects[effects.population.eq(pop)].set_index("site")
        estimates=by_pop.loc[site_ids,["celltype_ATAC_log2","cells_Control","cells_Het"]].copy()
        estimates.columns=["effect","Control","Het"]
    models=exons[exons.gene.isin(genes)]
    lo=int((min(models.left.min(),link.start1)-4000)//1000*1000)
    hi=int(np.ceil((max(models.right.max(),link.end2)+4000)/1000)*1000)
    if "--from-fragments" not in sys.argv:
        bins = read(P / track_name)
        edges = np.arange(lo, hi + 1, 100)
        assert np.array_equal(bins.start0, edges[:-1]) and bins.chr.eq(chrom).all()
        coverage = {g: bins[g + "_CPM"].to_numpy() for g in colors}
    else:
        data=regional_fragments(chrom,lo,hi,pop)
        bin_width=100
        edges=np.arange(lo,hi+1,bin_width)
        coverage={}
        for arm in colors:
            arm_data=data[data["gt"].eq(arm)]
            coverage[arm]=binned_coverage(arm_data,lo,hi,bin_width)
            for r in focus.itertuples():
                hits=arm_data[(arm_data.left<r.right)&(arm_data.right>r.left)]
                assert hits.cell.nunique()==estimates.loc[r.Index,arm]
        pd.DataFrame({"chr":chrom,"start0":edges[:-1],"end":edges[1:],
                      "Control_CPM":coverage["Control"],"Het_CPM":coverage["Het"]}).to_csv(P/track_name,sep="\t",index=False)
    cap=max(5,5*int(np.ceil(max(map(max,coverage.values()))/5)))
    x=.86;w=6.40
    pg.title(.13,y,letter,title)
    pg.text(x+w,y+.01,f"0–{cap} CPM",ha="right",size=6.7,color="#60656a")
    ax=pg.ax(x,y+.25,w,1.91)
    ax.set(xlim=(lo,hi),ylim=(0,1))
    ax.axis("off")
    cent=focus.eval("(left + right)/2").to_numpy()
    for k,(r,position,label) in enumerate(zip(focus.itertuples(),cent,["Distal site","Promoter"])):
        ax.axvspan(r.left,r.right,ymin=.363,ymax=.88,facecolor=SITE_BAND,lw=0,zorder=0)
        ax.plot(position,.884,marker="v",ms=4.4,color=SITE_POINTER,mew=0)
        ax.text(position,.932,f"{label}  {estimates.loc[r.Index,'effect']:+.2f}".replace("-","−") + r" $\log_2$FC",ha="left" if k==0 else "right",fontsize=7.3)
    for (arm,color),base in zip(colors.items(),[.700,.495]):
        ax.stairs(base+.173*coverage[arm]/cap,edges,baseline=base,fill=True,color=color,lw=.35)
        ax.hlines(base,lo,hi,color="#929399",lw=.5)
        ax.text(-.018,base+.08,arm,transform=ax.get_yaxis_transform(),ha="right",va="center",color=color,weight="bold",size=7)
    peaksets=[intersections(df,chrom,lo,hi) for df in (primary,alt)]
    for r in pd.concat(peaksets).itertuples():
        ax.add_patch(Rectangle((r.left,.363),r.right-r.left,.036,facecolor=INK,lw=0))
    ax.text(-.018,.381,CHIP_LABEL,transform=ax.get_yaxis_transform(),ha="right",va="center",size=6.7,linespacing=1.12)
    a=(link.start1+link.end1)/2;b=(link.start2+link.end2)/2
    arc=np.linspace(0,1,140)
    ax.plot(a+(b-a)*arc,.212+.103*np.sin(np.pi*arc),color=VIOLET,lw=1.15)
    for l,h in [(link.start1,link.end1),(link.start2,link.end2)]:
        ax.add_patch(Rectangle((l,.203),h-l,.020,facecolor=VIOLET,lw=0))
    ax.text(-.018,.240,"WT PLAC-seq",transform=ax.get_yaxis_transform(),ha="right",va="center",size=6.7)
    for gene in genes:
        d=models[models.gene==gene]
        col=OTHER if gene in neighbour_genes else MODEL
        gene_model(ax,d,.136,lo,hi,color=col,body=.041)
        ax.text((d.left.min()+d.right.max())/2,.089,gene,ha="center",va="center",size=7.1,style="italic",color=col)
    ax.hlines(.045,lo,hi,color="#9699a0",lw=.52)
    for tick in range(int(np.ceil(lo/25000))*25000,hi,25000):
        ax.vlines(tick,.025,.045,color="#888",lw=.6)
        ax.text(tick,.006,f"{tick/1e6:.3f}",ha="center",va="top",size=6.5)
    ax.text(-.018,.015,chrom+" (Mb)",transform=ax.get_yaxis_transform(),ha="right",va="center",size=6.55)

if "--supp-only" not in sys.argv:
    main=Page(7.74)
    main.embed(ROOT/"panels/4A.pdf",.12,.08,3.47)
    site_bars(main)
    promoter_terms(main,2.57)
    id4="M_chr13_48260750_48261050"
    main.title(4.12,2.57,"D","Id4")
    zoom(main,4.89,2.94,2.49,"",id4,"Pooled")
    gene_overview(main,4.89,4.48,2.49,["Id4","A330033J07Rik"],[id4])
    contact_locus(main,5.41,"E","Map1b",["Mrps27","Map1b"],
                  ["M_chr13_99353076_99353376","M_chr13_99515099_99515399"],"Pooled",
                  read(T/"S4_Map1b_contact.tsv").iloc[0],"4E_continuous_track.tsv.gz")
    main.save(ROOT/"Figure_4_proposed.pdf")
if "--main-only" in sys.argv:
    sys.exit(0)

sup=Page(6.68)
# Use the original QC plots at the dimensions of their new slots so that the
# axes widen while the fonts, points and stroke widths keep their print sizes.
qc_slots = [
    ("S4A", .13, .07, 2.36, 2.05),
    ("S4B", 2.64, .07, 2.36, 2.05),
    ("S4C", 5.15, .07, 2.36, 2.05),
    ("S4D", .13, 2.34, 4.00, 1.90),
]
with matplotlib.rc_context():
    qc = runpy.run_path(str(ROOT.parent / "figure_4/v6/scripts/02_plot.py"))
    for letter, left, top, width, height in qc_slots:
        panel = qc["make_panel"](letter, width * 72, height * 72)
        panel.texts[0].set_fontsize(12)
        buffer = BytesIO()
        panel.savefig(buffer, format="pdf")
        plt.close(panel)
        buffer.seek(0)
        sup.embed(buffer, left, top, width)

sup.title(4.28,2.36,"E","E14.5 reference peaks")
summary=read(T/"motif_regions/public_reference_summary.tsv")
ref_labels={"WT_forebrain_CTCF":"Forebrain CTCF","WT_whole_brain_CTCF":"Brain CTCF","WT_forebrain_ATAC":"Forebrain ATAC"}
styles=[("#645078","o"),("#af7741","s"),("#8d969c","^")]
ax=sup.ax(5.43,2.88,1.94,.98)
for j,(group,(col,mark)) in enumerate(zip(["Lower in Het","Higher in Het","Below threshold"],styles)):
    data=summary[summary.direction.eq(group)].set_index("reference").loc[list(ref_labels)]
    ax.scatter(data.percent,np.arange(2,-1,-1)+(1-j)*.19,s=19,marker=mark,color=col,label=group)
ax.set(xlim=(0,103),ylim=(-.48,2.48),yticks=[2,1,0],yticklabels=list(ref_labels.values()),xticks=[0,25,50,75,100],xlabel="Regions overlapping reference (%)")
ax.spines["left"].set_visible(False)
ax.tick_params(labelsize=7)
ax.xaxis.label.set_size(7.3)
ax.legend(loc="upper left",bbox_to_anchor=(4.51/sup.w,1-2.61/sup.h),
          bbox_transform=sup.fig.transFigure,frameon=False,fontsize=6.6,ncol=3,
          columnspacing=.75,handletextpad=.3,handlelength=.9,borderaxespad=0,borderpad=0)
s=read(T/"browser_Spred1_contact.tsv").iloc[0]
assert s.chr1==s.chr2==sites.loc["Peak_20162","chr"]
contact_locus(sup,4.38,"F","Spred1 (RG1)",["Spred1"],["Peak_20162","Peak_26855"],
              "RG1",s,"S4F_continuous_track.tsv.gz")
sup.save(ROOT/"Figure_S4_proposed.pdf")
