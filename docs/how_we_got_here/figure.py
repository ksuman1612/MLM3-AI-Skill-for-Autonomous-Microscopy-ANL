"""Success of every version of every skill, read from the run logs (results/*/*/ledger.json)."""
import json, glob, os
from pathlib import Path
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
R=Path(__file__).resolve().parents[2]; plt.rcParams.update({"font.size":12})
T=[("tem_autofocus","Autofocus"),("center_c2_aperture","C2 aperture"),("eucentric_height","Eucentric height"),("raster_count","Raster count"),("find_particles","Find particles")]
f,ax=plt.subplots(1,5,figsize=(18,4.2),sharey=True,constrained_layout=True)
for a,(t,n) in zip(ax,T):
    x=[]; y=[]; c=[]; lab=[]
    for r,p in enumerate(sorted((R/"results"/t).glob("*/ledger.json")),1):
        d=json.loads(p.read_text())
        for v in d["versions"]:
            lab.append("run %d\n%s"%(r,v["version"])); x.append(len(x)); ran="train" in v; y.append(v.get("train") or 0); c.append("#bbbbbb" if not ran else "#2a78b5")
            if not ran: a.text(x[-1],.03,"refused by\nrule check",rotation=90,ha="center",va="bottom",fontsize=10,color="#555555")
            elif not y[-1]: a.text(x[-1],.03,"0",ha="center",va="bottom")
            if t=="find_particles" and r==2: c[-1]="#e0a030"
    a.bar(x,y,color=c,width=.7); a.set_xticks(x,lab,fontsize=10); a.set_title(n); a.set_ylim(0,1.05); m=(len(x)-1)/2; a.set_xlim(m-3.5,m+3.5)
    a.spines[["top","right"]].set_visible(False)
ax[0].set_ylabel("Score on the 5 development starts"); ax[4].text(.98,1.0,"orange: stage error removed,\nnot official",transform=ax[4].transAxes,ha="right",va="top",fontsize=10)
f.savefig(Path(__file__).parent/"progress_all_skills.png",dpi=130)
