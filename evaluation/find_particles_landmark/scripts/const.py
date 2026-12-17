import sys,json,pickle; sys.path.insert(0,"runs/scratch")
from loc2 import *
from two import two
with twin.fresh(7617,"runs/p7.log"):
    m=skills.connect(7617); cfg=skills._cfg(m); o=m.optics; f=o.focusing.tem; st=m.specimen.stage; OUT=[]
    def im(): r=m.acquisition.acquire_camera_image(CameraType.BM_CETA,N,.3); return np.asarray(r.data,float),r.metadata.binary_result.pixel_size.x*1e9,np.array(json.loads(cfg.get_value("twin.mtruth"))["last"]["centre_nm"])
    for s in (1,2,3,5):
        skills.prepare(m,"find_particles",s); i0=o.intensity; o.magnification.value=min(o.magnification.available_values,key=lambda v:abs(v.nominal-8300)); o.intensity=.7; f.defocus=-16e-6; c=c0=im()[2]; p0=st.position
        for ax in (0,1):
            for D in (1250,1550):
                goal=np.array([20000.,20000.]); goal[ax]=45000-D
                for _ in range(8):
                    d=goal-c
                    if abs(d[ax])<150 and abs(d[1-ax])<9000: break
                    q=st.position; st.absolute_move(StagePosition(x=q.x+d[0]/.85*1e-9,y=q.y+d[1]/.85*1e-9)); b,px,c=im()
                r=ramp(b,px,ax,True); true=45000-c[ax]
                if not r: print("none",s,ax,true); continue
                v,e,e1=two(r[1],r[2],true); q=st.position; rd=np.array([q.x,q.y])*1e9; OUT.append((s,ax,true,c,c0,rd,r[1],r[2],px)); print("start",s,"axis",ax,"true edge %5.0f | second ramp minus true edge %7.1f width %5.0f fit %.4f | hidden stage error now %6.0f"%(true,v[0]-true,v[1],e,(c-rd)[ax]),"start centre",np.round(c0[ax]),flush=True)
        o.intensity=i0
    pickle.dump(OUT,open(O+"const.pkl","wb"))
