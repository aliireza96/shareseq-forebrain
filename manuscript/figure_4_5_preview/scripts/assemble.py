from pathlib import Path
import shutil
import numpy as np
import pandas as pd
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from pypdf import PdfReader, PdfWriter, Transformation

out=Path(__file__).resolve().parents[1]
tab=out/"tables"
pan=out/"panels"
pan.mkdir(exist_ok=True)
src=out.parent/"figure_4/v5"
mm=72/25.4
mpl.rcParams.update({"font.family":"Arial","font.size":7,"axes.spines.top":False,"axes.spines.right":False,"axes.linewidth":.5,"xtick.major.width":.5,"ytick.major.width":.5,"xtick.major.size":2,"ytick.major.size":2,"pdf.fonttype":42,"axes.labelcolor":"#282828","text.color":"#282828","legend.frameon":False})
ink="#333333"; teal="#01665e"; brown="#8c510a"
def rd(p): return pd.read_csv(p,sep="\t")
def fig(letter,w,h,title=""):
    f=plt.figure(figsize=(w/25.4,h/25.4))
    f.text(.012,.985,letter,va="top",fontsize=10,weight="bold")
    if title:f.text(.09,.978,title,va="top",weight="bold",fontsize=8)
    return f
def save(f,name):
    f.savefig(pan/(name+".pdf"));plt.close(f)
def assembly(name,width,height,layout):
    book=PdfWriter(); page=book.add_blank_page(width*mm,height*mm)
    for k,x,y in layout:
        p=PdfReader(pan/(k+".pdf")).pages[0]
        page.merge_transformed_page(p,Transformation().translate(x*mm,(height-y)*mm-float(p.mediabox.height)))
    with open(out/(name+".pdf"),"wb") as dst:book.write(dst)
shutil.copyfile(src/"panels/4A.pdf",pan/"4A.pdf")
# Figure 5 uses exactly the existing per-population selection and denominator for each screen.
d=rd(src/"data/4B_counts.tsv")
floor=rd(out.parent.parent/"study/motif_screen/tables/V_fdr_floor_by_celltype.tsv").set_index("cell_type").gated.to_dict()
floor["SPN"]=123
assert d[["lower","higher"]].to_numpy().sum()==99
f=fig("A",116,60,"Lineage TF motifs in litter A females")
ax=f.add_axes([.27,.19,.65,.65]);y=np.arange(len(d))
ax.barh(y,d.lower,color=teal);ax.barh(y,d.higher,left=d.lower,color=brown)
for i,r in enumerate(d.itertuples()):
    ax.text(r.lower+r.higher+.4,i,f"{r.lower+r.higher} / {floor[r.population]}",va="center",fontsize=6.2)
ax.set_yticks(y,[p.split(" (")[0] for p in d.population]);ax.invert_yaxis();ax.set_xlim(0,23);ax.set_xlabel("Candidate motifs (FDR < 0.10)");ax.set_xticks([0,5,10,15,20])
f.legend([Patch(color=teal),Patch(color=brown)],["Lower in Het","Higher in Het"],loc="upper left",bbox_to_anchor=(.25,.94),ncol=2,fontsize=6.5)
save(f,"5A")
mot=rd(src/"data/selected_motifs.tsv")
sequence=["RG1","RG2","Dorsal IPC","Ventral IPC","Cortical ExN","MGE-CIN (Lhx6+)","MGE-pallidal (Lhx8+)"]
layout=[("5A",2,2)]
for l,p,x,y in zip("BCDEFGH",sequence,[122,2,62,122,2,62,122],[2,64,64,64,120,120,120]):
    s=mot[mot.population==p].sort_values("effect_screen",ascending=False);assert len(s)>0
    f=fig(l,58,56,p.split(" (")[0]);ax=f.add_axes([.34,.21,.62,.64]);ys=np.arange(len(s))
    ax.barh(ys,s.effect_screen,color=np.where(s.effect_screen<0,teal,brown),height=.65)
    ax.set_yticks(ys,s.motif,fontsize=6.3);ax.invert_yaxis();ax.axvline(0,color="#555",lw=.6)
    ax.set_xlim(-.5,.5);ax.set_xticks([-.4,0,.4]);ax.set_xlabel("Motif accessibility, Het − control",fontsize=6.2)
    save(f,"5"+l);layout.append(("5"+l,x,y))
assembly("Figure_5_lineage_TFs",183,179,layout)
