import sys,json,pickle,numpy as np,importlib.util
from factory import twin
from mlm3 import skills
S="runs/scratch/"
sp=importlib.util.spec_from_file_location("fp",S+"fp/find_particles.py"); F=importlib.util.module_from_spec(sp); sp.loader.exec_module(F)
D=[]
with twin.fresh(7617,"runs/p7.log"):
    m=skills.connect(7617); cfg=skills._cfg(m); cm=F.corner_misfit
    T=lambda: np.array(json.loads(cfg.get_value("twin.mtruth"))["last"]["centre_nm"])
    for s in map(int,sys.argv[1:]):
        skills.prepare(m,"find_particles",s); o=m.optics; i0=o.intensity; o.magnification.value=min(o.magnification.available_values,key=lambda v:abs(v.nominal-8300)); o.intensity=.7; o.focusing.tem.defocus=-16e-6; W=[]
        def wrap(q,p,off): 
            r=cm(q,p,off); t=T(); W.append(dict(s=s,q=q,off=np.array(off),t=t,best=p[r.argmin()]-t,fit=r.min(),n=len(p),near=np.abs(p-t).max(1).min(),tm=m.specimen.stage.position.a)); return r
        F.corner_misfit=wrap; p=m.specimen.stage.position; F.move(m,np.array([42200.,42200.])-np.array([p.x,p.y])*1e9,9); L=[]; r=F.locate(m,L); e=None if r is None else np.round(r[0]-T(),1); print("start",s,"error",e,L,flush=True); D.append(W); o.intensity=i0
        pickle.dump(D,open(S+"man/rec.pkl","wb"))
