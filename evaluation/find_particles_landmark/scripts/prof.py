import sys,json,pickle; sys.path.insert(0,"runs/scratch")
from loc2 import *
with twin.fresh(7617,"runs/p7.log"):
    m=skills.connect(7617); cfg=skills._cfg(m); o=m.optics; f=o.focusing.tem; st=m.specimen.stage; skills.prepare(m,"find_particles",1)
    o.magnification.value=min(o.magnification.available_values,key=lambda v:abs(v.nominal-8300)); o.intensity=.7; f.defocus=-16e-6; OUT=[]
    def im(): r=m.acquisition.acquire_camera_image(CameraType.BM_CETA,N,.3); return np.asarray(r.data,float),r.metadata.binary_result.pixel_size.x*1e9,np.array(json.loads(cfg.get_value("twin.mtruth"))["last"]["centre_nm"])
    c=im()[2]; flat=None
    for D in (6000,900,1100,1250,1400,1550,1700,1850,2000,2080,2120,2200,2400):
        for _ in range(8):
            d=np.array([45000-D,20000.])-c
            if abs(d[0])<25 and abs(d[1])<800: break
            q=st.position; st.absolute_move(StagePosition(x=q.x+d[0]/.85*1e-9,y=q.y+d[1]/.85*1e-9)); b,px,c=im()
        r=ramp(b,px,0,True); true=45000-c[0]
        if r is None: print("D",D,"no ramp",np.round(c)); continue
        (z,wd),g,p=r; q=nd.uniform_filter1d(p,7); lv=[g[np.nonzero(q>l)[0][-1]] for l in (.9,.8,.7,.6,.5,.4,.3,.2,.1,.05)]; OUT.append((true,g,p,b,px))
        print("true edge %5.0f  fit mid %5.0f width %4.0f | position of level .9 to .05:"%(true,z,wd),*[int(v) for v in lv],"| tilt %.5f"%(st.position.a or 0),flush=True)
    pickle.dump(OUT,open(O+"prof.pkl","wb"))
