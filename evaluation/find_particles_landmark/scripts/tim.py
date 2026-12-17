import sys; sys.path.insert(0,"runs/scratch")
from walk import *
with twin.fresh(7617,"runs/p7.log"):
    m=skills.connect(7617); o=m.optics; f=o.focusing.tem; st=m.specimen.stage; skills.prepare(m,"find_particles",1); o.magnification.value=min(o.magnification.available_values,key=lambda v:abs(v.nominal-8300)); o.intensity=.7; f.defocus=-16e-6
    for n in (512,1024,2048,512,1024,2048):
        t=time.time(); q=st.position; st.absolute_move(StagePosition(x=q.x+3e-6,y=q.y)); t1=time.time(); m.acquisition.acquire_camera_image(CameraType.BM_CETA,n,.3); print(n,"move %.2f s picture %.2f s"%(t1-t,time.time()-t1),flush=True)
