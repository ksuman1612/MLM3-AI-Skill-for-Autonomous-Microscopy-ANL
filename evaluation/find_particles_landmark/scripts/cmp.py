import json,numpy as np,importlib.util,pickle
from factory import twin
from mlm3 import skills
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
def load(p):
    sp=importlib.util.spec_from_file_location("k",p); F=importlib.util.module_from_spec(sp); sp.loader.exec_module(F); return F
S="runs/scratch/"; F=load(S+"fp/find_particles.py"); R={}
with twin.fresh(7621,"runs/p21.log"):
    m=skills.connect(7621); cfg=skills._cfg(m); v=list(m.optics.magnification.available_values); met=lambda: json.loads(cfg.get_value("twin.metrics"))
    for name in ("clean","after height and C2"):
        if name!="clean":
            for t in ("eucentric_height","center_c2_aperture"):
                G=load("skills/%s.py"%t); p,tr=skills.prepare(m,t,104); print(t,skills.check(m,t,p,tr,G.run(m,**p))[0])
        par,truth=skills.prepare(m,"find_particles",101); st=m.specimen.stage.position; m.optics.magnification.value=min(v,key=lambda q:abs(q.nominal-8300)); m.optics.intensity=.7; o=m.optics.focusing.tem; b=o.defocus
        F.align_beam_tilt(m,b,{}); a,_=F.grab(m,1024,.5); o.defocus=b-16e-6; im,px=F.grab(m,2048,1.0); M=met(); print(name,"z um %.2f"%(st.z*1e6),"defocus reading %.1f true %.1f"%(o.defocus*1e9,M["defocus_nm"]),"mean %.0f / %.0f"%(a.mean(),im.mean()),"contrast in focus %.4f under %.4f"%(F.rms_contrast(a),F.rms_contrast(F.bin2(im))),"px",px,"stig nm",M["objStig_nm"],"params",par)
        objs,sig=F.detect(im,par["aspect"][0]<=1.1); r=np.array([q[3]/q[4] for q in objs]); print("   objects",len(objs),"round",(r<1.5).sum(),"needles",(r>2.6).sum(),"noise",sig); R[name]=(a,im); o.defocus=b
f,ax=plt.subplots(2,2,figsize=(13,13))
for i,(n,(a,im)) in enumerate(R.items()):
    c=im.shape[0]//2; h=a.shape[0]//2
    for j,(x,t) in enumerate(((a[h-200:h+200,h-200:h+200],"in focus"),(im[c-400:c+400,c-400:c+400],"16 um under"))): ax[i,j].imshow(x,cmap="gray",vmin=np.percentile(x,.5),vmax=np.percentile(x,99.5)); ax[i,j].set_title(n+", "+t); ax[i,j].axis("off")
f.tight_layout(); f.savefig(S+"man/cmp.png",dpi=70)
