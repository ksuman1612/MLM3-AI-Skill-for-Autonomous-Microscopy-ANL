import json,time,numpy as np,importlib.util
from factory import twin
from mlm3 import skills
from autoscript_tem_microscope_client.structures import Point
sp=importlib.util.spec_from_file_location("k","skills/find_particles.py"); F=importlib.util.module_from_spec(sp); sp.loader.exec_module(F)
with twin.fresh(7620,"runs/p20.log"):
    m=skills.connect(7620); cfg=skills._cfg(m); d=m.optics.deflectors; o=m.optics.focusing.tem
    rc=lambda: round(json.loads(cfg.get_value("twin.metrics"))["rotationCentre_mrad"],3)
    v=list(m.optics.magnification.available_values)
    def shift(lo,hi,n=1024):
        b=o.defocus; P=[]
        for u in (lo,hi,lo): o.defocus=b-u*1e-6; im,px=F.grab(m,n,.3); P.append(F.particles_only(im))
        o.defocus=b; s1,q1=F.travel(P[0],P[1],px,np.zeros(2),400); s2,q2=F.travel(P[2],P[1],px,np.zeros(2),400); return (s1+s2)/2/(hi-lo),min(q1,q2),np.abs(s1-s2).max()   # nm per um = mrad
    for mis,s in ((104,102),(101,103),(None,1)):
        if mis: skills.prepare(m,"center_c2_aperture",mis)
        skills.prepare(m,"find_particles",s); m.optics.magnification.value=min(v,key=lambda q:abs(q.nominal-8300)); m.optics.intensity=.7
        print("== misalignment",mis,"start",s,"rotation centre",rc(),flush=True)
        for lo,hi in ((12,20),(10,22),(6,12)):
            t=time.time(); a,q,dr=shift(lo,hi); print("  focus pair",lo,hi,"mrad",np.round(a,2),"size %.2f"%np.hypot(*a),"match %.0f drift %.1f nm %.1f s"%(q,dr,time.time()-t),flush=True)
        b0=d.beam_tilt
        for dx,dy in ((3e-3,0),(0,3e-3)): d.beam_tilt=Point(x=b0.x+dx,y=b0.y+dy); a2,q,dr=shift(12,20); print("  +3 mrad",(dx>0,dy>0),"mrad",np.round(a2,2),"match %.0f"%q,"rotation centre",rc(),flush=True)
        d.beam_tilt=b0
