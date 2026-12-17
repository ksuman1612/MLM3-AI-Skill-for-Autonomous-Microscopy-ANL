import sys,json; sys.path.insert(0,"runs/scratch")
from loc2 import *
with twin.fresh(7617,"runs/p7.log"):
    m=skills.connect(7617); cfg=skills._cfg(m); o=m.optics; f=o.focusing.tem; st=m.specimen.stage; skills.prepare(m,"find_particles",1)
    o.magnification.value=min(o.magnification.available_values,key=lambda v:abs(v.nominal-8300)); o.intensity=.7; f.defocus=-16e-6
    def im(n=N): r=m.acquisition.acquire_camera_image(CameraType.BM_CETA,n,.3); return np.asarray(r.data,float),r.metadata.binary_result.pixel_size.x*1e9,json.loads(cfg.get_value("twin.mtruth"))["last"]
    def show(t):
        b,px,L=im(); c=L["centre_nm"]; r=ramp(b,px,0,True); print("%-22s"%t,"true edge %.1f"%(45000-c[0]),"y %.0f"%c[1],"mid %.0f width %.0f"%tuple(r[0]) if r else "no ramp",{k:v for k,v in L.items() if k in("field_nm","lod","seconds")},flush=True); return np.array(c)
    c=np.array(im()[2]["centre_nm"])
    for _ in range(6):
        d=np.array([45000-1150,20000.])-c
        if abs(d[0])<80: break
        q=st.position; st.absolute_move(StagePosition(x=q.x+d[0]/.85*1e-9,y=q.y+d[1]/.85*1e-9)); c=show("after move")
    for i in range(3): show("no move")
    f.defocus=0; show("defocus 0"); f.defocus=-16e-6; show("defocus -16 again")
    o.intensity=.9; show("C2 0.9"); o.intensity=.7
    i=m.optics.deflectors; 
    for k in (300,-150):
        q=st.position; st.absolute_move(StagePosition(x=q.x+k*1e-9,y=q.y)); show("x %+d"%k); show("no move")
    q=st.position; st.absolute_move(StagePosition(x=q.x,y=q.y+3e-6)); show("y +3000"); show("no move")
