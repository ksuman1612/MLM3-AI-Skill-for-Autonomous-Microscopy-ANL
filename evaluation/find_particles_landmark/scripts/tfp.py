"""Official check of the new find_particles on given starts (truth only used after the run, for printing)."""
import sys,json,time,importlib.util,numpy as np
from factory import twin,checker
from mlm3 import skills
P="runs/scratch/fp/find_particles.py"; print("rule check:",checker.check(open(P, encoding="utf-8").read()) or "ok"); sp=importlib.util.spec_from_file_location("fp",P); F=importlib.util.module_from_spec(sp); sp.loader.exec_module(F)
A=sys.argv[1:]; port=int(A[0]); OUT=[]
with twin.fresh(port,"runs/p%d.log"%port):
    m=skills.connect(port); cfg=skills._cfg(m)
    for s in map(int,A[1:]):
        par,truth=skills.prepare(m,"find_particles",s); p=m.specimen.stage.position; r0=np.array([p.x,p.y])*1e9; t=time.time()
        try: res=F.run(m,**(par or {}))
        except Exception as ex: import traceback; traceback.print_exc(); print("start",s,"crashed",flush=True); continue
        t=time.time()-t; ok,c=skills.check(m,"find_particles",par,truth,res); c=dict(c,passed=bool(ok)); d=res["diagnostics"]; tv=np.array(json.loads(cfg.get_value("twin.mtruth"))["last"]["centre_nm"]); q=m.specimen.stage.position
        e=None if "view_minus_start_nm" not in d else np.round(np.array(d["view_minus_start_nm"])+r0-tv,1); OUT.append((s,t,c,e))
        print("start",s,"%.0f s"%t,{k:(round(v,3) if isinstance(v,float) else v) for k,v in c.items() if not isinstance(v,(list,dict))},"position error",e,"| corner pictures",len(d["corner_pictures"]),d["corner_pictures"][-1:],"locate/back s",d["seconds_locate"],d["seconds_back"],"weakest",d.get("weakest_match"),"last",d.get("last_match"),"| stage error left",np.round(tv-np.array([q.x,q.y])*1e9),flush=True)
