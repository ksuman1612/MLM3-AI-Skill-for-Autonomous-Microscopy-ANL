import sys,numpy as np
sys.path.insert(0,"./external/EDMORE/vendor/talos-twin")
from tem_twin3.multiscale import specimen as ms, engine, context
import time
orig=context.RenderContext.field; seen={}
def field(self,fn,scale,key=None,**k):
    r=orig(self,fn,scale,key=key,**k)
    if key=="grid": seen["cov"]=np.asarray(r); seen["win"]=self.win
    return r
context.RenderContext.field=field
eng=engine.Engine(ms.build("MgO_Au_ZnO_powder"))
o=dict(ht_kv=300,lam_nm=.00196875,df_nm=-16000.0,Cs_nm=1.3e6,C5_nm=0.0,A1_nm=0.0,phiA1=0.0,A2_nm=0.0,phiA2=0.0,tau_mrad=[0.0,0.0],illum_rad=5e-6,delta_nm=1.6,obj_in=False,obj_r_mrad=18,obj_off_mrad=[0,0],tilt_rad=[0,0],orient_rad=0.0,mode="img")
for field_nm in (7148.37,3500.,1700.,800.,400.,200.):
  for D in (0.,.03*field_nm,.11*field_nm):
    t=time.time()
    try: eng.image(o,(45000-D,20000.),field_nm,1024,rot_rad=np.deg2rad(83.7),k3=-.002,truth=False)
    except Exception as ex: print(field_nm,repr(ex)[:200]); break
    c=seen["cov"]*np.ones((seen["win"].n,)*2); w=seen["win"]; x=(np.arange(w.n)-(w.n-1)/2)*w.d; p=c[w.n//2]; i=np.nonzero((p>.001)&(p<.999))[0]
    print("field %6.0f edge %6.1f drawn from %7.1f to %7.1f (px %.2f) %.1fs"%(field_nm,D,x[i[0]] if len(i) else np.nan,x[i[-1]] if len(i) else np.nan,w.d,time.time()-t),flush=True)
