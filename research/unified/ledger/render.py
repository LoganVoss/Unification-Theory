"""Render the proposed synthetic instrument's signed-work audit."""
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.ticker import MaxNLocator

root=Path(__file__).resolve().parent
data=root/"data"
trace=np.genfromtxt(data/"nominal_trace.csv",names=True,delimiter=",")
rows=np.genfromtxt(data/"windows.csv",names=True,dtype=None,encoding="utf8",delimiter=",")
rows=rows[rows["run"]=="reciprocal_rest"]
summary=json.loads((data/"results.json").read_text())["runs"]
plt.rcParams.update({"font.size":8.5,"axes.spines.top":False,"axes.spines.right":False,"axes.labelcolor":"#252a30"})
fig=plt.figure(figsize=(9.1,5.5),layout="constrained")
gs=fig.add_gridspec(2,2,width_ratios=(1.85,1),height_ratios=(1,1.15))
ax=fig.add_subplot(gs[0,0])
for n,c,label in [("X_m","#147687","Carrier X"),("W_m","#b64c31","Probe W")]:
    ax.plot(trace["t_s"],trace[n]*1000,lw=1.1,color=c,label=label)
ax.set(xlim=(0,8),ylabel="Position (mm)",title="A    Two pickups on one simulated release")
ax.legend(loc="lower right",ncol=2,frameon=False,fontsize=8)
ax.tick_params(labelbottom=False)
eq=fig.add_subplot(gs[1,0],sharex=ax)
t=rows["start_s"]+.125
eq.axhline(0,color="#999999",lw=.6)
eq.plot(t,rows["predicted_bare_X_J"]*1000,"-",lw=1.3,color="#262d38",label="Spring law")
for column,sd,sgn,style,color,label in [("B_X_J","conditional_sd_residual_X_J",1,"o","#147687","Carrier"),("B_W_plus_V_J","conditional_sd_residual_W_J",-1,"x","#b64c31","Negative probe + bond")]:
    eq.errorbar(t,sgn*rows[column]*1000,yerr=2*rows[sd]*1000,fmt=style,ms=3.7,lw=.7,color=color,label=label)
eq.legend(loc="upper left",bbox_to_anchor=(0,-.19),frameon=False,ncol=3,fontsize=7.5)
eq.set(xlabel="Time after release (s)",ylabel="Work per 250 ms (mJ)",title="B    Work delivered to the carrier changes sign")
right=fig.add_subplot(gs[:,1])
keys=['reciprocal_rest','reciprocal_phase_plus','reciprocal_phase_minus','one_way','replay_metered']
labels=['Release at rest','Positive seed','Negative seed','Recoil removed','Metered replay']
y=np.arange(5)[::-1]
right.axvspan(.8,1.2,color='#dce8df',label='Slope acceptance')
right.axvline(0,color='#888',lw=.7)
for i,(c,mark,label) in enumerate([('#147687','o','Carrier'),('#b64c31','x','Probe + bond')]):
    right.scatter([summary[k]['slopes'][i] for k in keys],y+(.09 if i==0 else -.09),c=c,marker=mark,s=38,label=label)
right.set(yticks=y,yticklabels=labels,xlabel="Measured / predicted work slope",xlim=(-.16,1.3),ylim=(-.62,4.55),title="C    Testing the recoil term")
right.xaxis.set_major_locator(MaxNLocator(4))
right.legend(loc='upper left',bbox_to_anchor=(0,-.095),frameon=False,ncol=2,fontsize=7)
for a in (ax,eq,right):
    a.title.set_fontsize(9.4);a.title.set_ha('left');a.title.set_position((0,1));a.grid(axis='y',alpha=.13)
(root/"figures").mkdir(exist_ok=True)
fig.savefig(root/"figures/signed_release.png",dpi=220)
