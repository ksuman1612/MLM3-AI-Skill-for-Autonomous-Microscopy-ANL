import json,time,numpy as np,importlib.util
from factory import twin
from mlm3 import skills
def load(p):
    sp=importlib.util.spec_from_file_location("k",p); F=importlib.util.module_from_spec(sp); sp.loader.exec_module(F); return F
S="runs/scratch/"; F=load(S+"fp/find_particles.py")
with twin.fresh(7621,"runs/p21.log"):
    m=skills.connect(7621); v=list(m.optics.magnification.available_values); cfg=skills._cfg(m)
    for a,b in ((104,104),(102,103)):
        for t,s in (("eucentric_height",a),("center_c2_aperture",b)):
            G=load("skills/%s.py"%t); p,tr=skills.prepare(m,t,s); out=G.run(m,**p); ok,d=skills.check(m,t,p,tr,out); print(t,s,ok,d,"verified",out.get("verified"),flush=True)
    par,truth=skills.prepare(m,"find_particles",101); m.optics.magnification.value=min(v,key=lambda q:abs(q.nominal-8300)); m.optics.intensity=.7; o=m.optics.focusing.tem; b=o.defocus
    F.align_beam_tilt(m,b,{})
    for e in (.5,2.,6.): t=time.time(); a,_=F.grab(m,1024,e); print("in focus 1024 px, %.1f s exposure"%e,"took %.1f s"%(time.time()-t),"mean %.0f max %.0f contrast %.4f"%(a.mean(),a.max(),F.rms_contrast(a)),flush=True)
    o.defocus=b-16e-6
    for e in (1.,3.,6.,10.): t=time.time(); im,px=F.grab(m,2048,e); dt=time.time()-t; objs,sig=F.detect(im,False); r=np.array([q[3]/q[4] for q in objs]); print("under 2048 px, %.1f s exposure"%e,"took %.1f s"%dt,"mean %.0f max %.0f noise %.4f"%(im.mean(),im.max(),sig),"objects",len(objs),"round",(r<1.5).sum(),"needles",(r>2.6).sum(),flush=True)
    o.defocus=b
