"""One before/after picture pair per skill, on development start 1 of the twin. Usage: python pictures.py PORT"""
import sys, importlib.util, numpy as np
from pathlib import Path
from factory import twin
from mlm3 import skills
from autoscript_tem_microscope_client.enumerations import CameraType
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
R=Path(__file__).resolve().parents[2]; port=int(sys.argv[1]); plt.rcParams.update({"font.size":12})
def grab(m):
    r=m.acquisition.acquire_camera_image(CameraType.BM_CETA,1024,.5); return np.asarray(r.data,float),r.metadata.binary_result.pixel_size.x*1e6
def show(A,im,px,t):
    h=px*im.shape[0]/2; lo,hi=np.percentile(im,(.5,99.5)); A.imshow(im,cmap="gray",vmin=lo,vmax=max(hi,lo+1),extent=[-h,h,-h,h]); A.set_title(t); A.set_xlabel("µm")
N=[("tem_autofocus","Autofocus"),("center_c2_aperture","C2 aperture"),("eucentric_height","Eucentric height"),("raster_count","Raster count")]
f,ax=plt.subplots(2,4,figsize=(17,9),constrained_layout=True)
with twin.fresh(port,R/("runs/pictures%d.log"%port)):
    m=skills.connect(port)
    for j,(t,n) in enumerate(N):
        sp=importlib.util.spec_from_file_location(t,R/"skills"/(t+".py")); F=importlib.util.module_from_spec(sp); sp.loader.exec_module(F)
        p,truth=skills.prepare(m,t,1); st=m.specimen.stage; tilt=np.deg2rad(5)
        def look():
            if t!="eucentric_height": return grab(m)
            q=st.position; i0=m.optics.intensity; m.optics.intensity=.6; a,px=grab(m); from autoscript_tem_microscope_client.structures import StagePosition as P
            st.absolute_move(P(a=tilt)); b,_=grab(m); st.absolute_move(P(a=q.a)); m.optics.intensity=i0; return a,b,px
        own=[]
        class Keep:                                     # passes everything on and keeps the skill's own pictures
            def __init__(self,x): self.x=x
            def __getattr__(self,k): return getattr(self.x,k)
            def acquire_camera_image(self,*a,**k): r=self.x.acquire_camera_image(*a,**k); own.append((np.asarray(r.data,float),r.metadata.binary_result.pixel_size.x*1e6)); return r
        class Scope:
            def __init__(self,x): self.x=x; self.acquisition=Keep(x.acquisition)
            def __getattr__(self,k): return getattr(self.x,k)
        a=look(); out=F.run(Scope(m) if t=="raster_count" else m,**p); ok,d=skills.check(m,t,p,truth,out); b=look() if t!="raster_count" else own[-1]; print(t,"passed" if ok else "failed",{k:v for k,v in d.items() if isinstance(v,(int,float))},flush=True)
        for i,(w,v) in enumerate((("before",a),("after",b))):
            if len(v)==2: show(ax[i,j],*v,n+": "+(w if t!="raster_count" or w=="before" else "the picture it counts in"))
            else: h=v[2]*512; s=lambda x:np.clip((x-np.percentile(x,.5))/(np.ptp(np.percentile(x,(.5,99.5)))+1e-9),0,1); ax[i,j].imshow(np.dstack([s(v[0]),s(v[1]),s(v[1])]),extent=[-h,h,-h,h]); ax[i,j].set_title(n+": "+w+"\n(red: 0°, cyan: 5° tilt)"); ax[i,j].set_xlabel("µm")
f.savefig(Path(__file__).parent/"before_after.png",dpi=90)
