import sys; sys.path.insert(0,"runs/scratch")
import walk as w
from walk import *
from scipy.optimize import least_squares
with twin.fresh(7617,"runs/p7.log"):
    m=skills.connect(7617); cfg=skills._cfg(m); o=m.optics; f=o.focusing.tem; st=m.specimen.stage; skills.prepare(m,"find_particles",1)
    vals=list(o.magnification.available_values); print([int(v.nominal) for v in vals if 1500<v.nominal<12000],"C2 now",o.intensity); f.defocus=-16e-6
    for want in (2600,3400,4300,5300,8300):
        v=min(vals,key=lambda v:abs(v.nominal-want)); o.magnification.value=v
        for c2 in (.7,.85,1.0):
            o.intensity=c2; t=time.time(); r=m.acquisition.acquire_camera_image(CameraType.BM_CETA,N,.3); t=time.time()-t; a=np.asarray(r.data,float); px=r.metadata.binary_result.pixel_size.x*1e9; b=np.median(a.reshape(8,128,8,128),axis=(1,3)); print(int(v.nominal),"field %.0f"%(px*N),"C2",c2,"even %.2f level %.0f t %.1f"%(b.min()/max(b.max(),1),b.mean(),t),flush=True)
            if b.min()>.6*b.max() and b.mean()>50: break
        def im(): r=m.acquisition.acquire_camera_image(CameraType.BM_CETA,N,.3); return np.asarray(r.data,float),np.array(json.loads(cfg.get_value("twin.mtruth"))["last"]["centre_nm"])
        a,c0=im(); pa=prep(a); w.SC=.9999
        for d in ((.35,0),(0,.35)):
            q=st.position; D=np.array(d)*px*N; st.absolute_move(StagePosition(x=q.x+D[0]*1e-9,y=q.y+D[1]*1e-9)); b,c=im(); pb=prep(b); s,k=shift(pa,pb,pix((c-c0)*1.,px),120); e=spec(s,px); tr=c-c0
            rot=np.rad2deg(np.arctan2(e[1],e[0])-np.arctan2(tr[1],tr[0])); print("   tracked",np.round(e,1),"true",np.round(tr,1),"rot off %.3f deg scale %.5f peak %.0f"%((rot+180)%360-180,np.hypot(*e)/np.hypot(*tr),k),flush=True); pa,c0=pb,c
