import sys,json,numpy as np,importlib.util
from factory import twin
from mlm3 import skills
S="runs/scratch/"
sp=importlib.util.spec_from_file_location("fp",S+"fp/find_particles.py"); F=importlib.util.module_from_spec(sp); sp.loader.exec_module(F)
with twin.fresh(7617,"runs/p7.log"):
    m=skills.connect(7617); cfg=skills._cfg(m); skills.prepare(m,"find_particles",5); o=m.optics; o.magnification.value=min(o.magnification.available_values,key=lambda v:abs(v.nominal-8300)); o.intensity=.7; o.focusing.tem.defocus=-16e-6
    T=lambda: np.array(json.loads(cfg.get_value("twin.mtruth"))["last"]["centre_nm"])
    cm=F.corner_misfit; st={}
    def wrap(q,p,off):
        r=cm(q,p,off); t=T(); st.setdefault("t0",t) if not np.any(off) else None
        if not np.any(off): st["t0"]=t
        print("  off",np.round(off),"true off",np.round(st["t0"]-t),"misfit at truth %.3f"%cm(q,t[None],off)[0],"with true off %.3f"%cm(q,t[None],st["t0"]-t)[0],"best %.3f"%r.min(),"best-true",np.round(p[r.argmin()]-t),"n",len(p),"nearest cand",np.round(np.abs(p-t).max(1).min()),"tilt",np.rad2deg(m.specimen.stage.position.a),flush=True); return r
    F.corner_misfit=wrap
    F.move(m,np.array([42200.,42200.]),9); L=[]; r=F.locate(m,L); print(L); print(None if r is None else r[0]-T())
