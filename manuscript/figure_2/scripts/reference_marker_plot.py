"""Plot RNA markers for the exact dorsal, LGE and MGE reference populations."""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
from matplotlib.cm import ScalarMappable
from reference_maps import save
from panel_data import DATA,read
rows=read(DATA/"S2_reference_markers.tsv")
names={
    "dorsal": {"Radial glia":"Radial glia","Cycling / IPC":"IPC","Neuron":"Excitatory neuron"},
    "LGE": {"Radial glia":"Apical progenitor","Cycling / IPC":"Cycling progenitor","Neuron":"Immature SPN"},
    "MGE": {"Cycling / IPC":"Cycling progenitor","Transitional":"Transitional progenitor","Neuron":"Interneuron"},
}
headers={"dorsal":"Dorsal cortex","LGE":"Lateral ganglionic eminence","MGE":"Medial ganglionic eminence"}
fig=plt.figure(figsize=(7.25,4.35))
norm=Normalize(0,np.ceil(max(float(r["logmean"]) for r in rows)))
for i,(lin,states) in enumerate(names.items()):
    ax=fig.add_axes([.192,.76-i*.292,.77,.132])
    sub=[r for r in rows if r["lineage"]==lin]
    genes=list(dict.fromkeys(r["gene"] for r in sub))
    xx=[genes.index(r["gene"]) for r in sub]; yy=[list(states).index(r["state"]) for r in sub]
    ax.scatter(xx,yy,s=[.46*float(r["pct"]) for r in sub],c=[float(r["logmean"]) for r in sub],
               cmap="Purples",norm=norm,edgecolors="#635a70",linewidths=.3)
    ax.set_xticks(range(len(genes)),genes,rotation=48,ha="right",rotation_mode="anchor",fontsize=7.6,fontstyle="italic")
    ax.set_yticks(range(3),states.values(),fontsize=7.6)
    ax.set(xlim=(-.55,len(genes)-.45),ylim=(2.45,-.45))
    ax.set_title(headers[lin],loc="left",fontsize=9.1,weight="bold",pad=3)
    ax.tick_params(length=0,pad=2)
    for spine in ax.spines.values():spine.set_visible(False)
handles=[plt.scatter([],[],s=.46*x,facecolor="#c4b7d5",edgecolor="#635a70",lw=.3) for x in (10,50,100)]
fig.legend(handles,["10%","50%","100%"],loc="center",bbox_to_anchor=(.765,.049),title="Cells expressing gene",ncol=3,
           frameon=False,fontsize=7.5,title_fontsize=8,handlelength=.85,columnspacing=.9,handletextpad=.35)
cax=fig.add_axes([.20,.037,.26,.018])
fig.colorbar(ScalarMappable(norm=norm,cmap="Purples"),cax=cax,orientation="horizontal")
cax.tick_params(labelsize=7,length=2,pad=1)
cax.set_title("log(1 + mean RNA per 10,000)",fontsize=8,pad=2)
save(fig,"S2B_reference_markers")
