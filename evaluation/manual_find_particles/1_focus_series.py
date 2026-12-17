"""By hand: focus series of the whole box for starts 1 (needles) and 2 (cubes 20-60 nm) at 8300x, C2 0.70."""
import json, pickle, time, numpy as np
from factory import twin
from mlm3 import skills
from autoscript_tem_microscope_client.enumerations import CameraType
O="runs/scratch/man/"
with twin.fresh(7614,"runs/p4.log"):
    m=skills.connect(7614); cfg=skills._cfg(m); f=m.optics.focusing.tem; mags=list(m.optics.magnification.available_values)
    for s in (1,2):
        par,tr=skills.prepare(m,"find_particles",s); m.optics.magnification.value=mags[0]; m.optics.intensity=.70
        D={"par":par,"tr":tr,"im":{}}
        for d in (0,-1,1,-2,2,-4,4,-8,8,-16,16):
            f.defocus=d*1e-6; t0=time.time(); r=m.acquisition.acquire_camera_image(CameraType.BM_CETA,4096,1.0); a=np.asarray(r.data,np.float32)
            L=json.loads(cfg.get_value("twin.mtruth"))["last"]; D["im"][d]=a; D["px"]=r.metadata.binary_result.pixel_size.x*1e9
            print(s,d,"mean %.0f std %.4f t %.1f s"%(a.mean(),a.std()/a.mean(),time.time()-t0),{k:v for k,v in L.items() if k!="objects"} if d==0 else "",flush=True)
        D["centre"]=L["centre_nm"]; D["reading"]=(m.specimen.stage.position.x*1e9,m.specimen.stage.position.y*1e9)
        cx,cy=D["centre"]; D["P"]=skills._particles("MgO_Au_ZnO_powder",cx-5200,cy-5200,cx+5200,cy+5200)
        pickle.dump(D,open(O+"s%d.pkl"%s,"wb"))
