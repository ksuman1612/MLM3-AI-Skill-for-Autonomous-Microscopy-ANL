"""Diagnosis only, uses ground truth: score find_particles versions raw and after removing the true stage offset."""
import glob, importlib.util, json, os, sys
from factory import twin
from mlm3 import skills
from autoscript_tem_microscope_client.enumerations import CameraType
def load(p):
    s=importlib.util.spec_from_file_location("s"+str(abs(hash(p))),p); m=importlib.util.module_from_spec(s); s.loader.exec_module(m); return m
vers=sorted(glob.glob("runs/factory/*-find_particles/v0[56]/find_particles.py"))
with twin.fresh(7613,"runs/p3.log"):
    m=skills.connect(7613); cfg=skills._cfg(m)
    def off():
        m.acquisition.acquire_camera_image(CameraType.BM_CETA,512,0.2); c=json.loads(cfg.get_value("twin.mtruth"))["last"]["centre_nm"]; p=m.specimen.stage.position
        return c[0]-p.x*1e9, c[1]-p.y*1e9
    for v in vers:
        mod=load(v)
        for s in range(1,6):
            par,tr=skills.prepare(m,"find_particles",s); ox,oy=off()
            try: out=mod.run(m,**par)
            except Exception as e: print(v[-25:-18],s,"ERR",str(e)[:100],flush=True); continue
            raw=skills.check(m,"find_particles",par,tr,out)[1]
            fix={"positions_nm":[[x+ox,y+oy] for x,y in out.get("positions_nm",[])]}
            d=skills.check(m,"find_particles",par,tr,fix)[1]
            print("%s seed %d size %s aspect %s offset %5.0f %5.0f | raw F1 %.2f | corrected F1 %.2f (true %d found %d matched %d)"%(v.split("/")[-2],s,par["size_nm"],par["aspect"],ox,oy,raw["f1"],d["f1"],d["true"],d["found"],d["matched"]),flush=True)
