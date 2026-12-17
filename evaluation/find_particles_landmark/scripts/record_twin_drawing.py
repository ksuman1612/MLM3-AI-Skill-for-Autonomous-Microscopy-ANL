"""Start the twin with a recorder on the multiscale drawing call (diagnosis only)."""
import sys,runpy,pickle
sys.path.insert(0,"./external/EDMORE/vendor/talos-twin")
from tem_twin3.multiscale import engine
orig=engine.Engine.image; LOG=[]
def image(self,optics,centre_nm,field_nm,n=512,**k):
    r=orig(self,optics,centre_nm,field_nm,n,**k)
    if n==1024:
        LOG.append(dict(o={a:b for a,b in dict(optics).items() if isinstance(b,(int,float,str,bool,list,tuple,type(None)))},c=tuple(centre_nm),field=field_nm,n=n,k={a:b for a,b in k.items() if a!="check"},image=r["image"],spec=self.specimen.spec,nmax=self.n_max,margin=self.margin,window=r["window"])); pickle.dump(LOG[-3:],open("runs/scratch/hook/log.pkl","wb"))
    return r
engine.Engine.image=image
from tem_twin3.multiscale import twin_bridge as tb
o2=tb.camera_rate
def cr(link,rate,info,frac,size,h):
    r=o2(link,rate,info,frac,size,h)
    if size==1024: pickle.dump(dict(rate=rate,out=r),open("runs/scratch/hook/rate.pkl","wb"))
    return r
tb.camera_rate=cr
import tem_twin3.multiscale as M
if hasattr(M,"camera_rate"): M.camera_rate=cr
sys.argv=["tem_twin3"]+sys.argv[1:]; runpy.run_module("tem_twin3",run_name="__main__",alter_sys=True)
