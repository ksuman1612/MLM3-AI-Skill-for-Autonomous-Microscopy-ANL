import sys,json,pickle,subprocess; sys.path.insert(0,"runs/scratch")
H="runs/scratch/hook/"
P0=subprocess.Popen
def P1(cmd,*a,**k): return P0([cmd[0],H+"run_twin.py"]+cmd[3:] if "tem_twin3" in cmd else cmd,*a,**k)
subprocess.Popen=P1
from loc2 import *
with twin.fresh(7617,"runs/p7.log"):
    m=skills.connect(7617); cfg=skills._cfg(m); o=m.optics; f=o.focusing.tem; st=m.specimen.stage; skills.prepare(m,"find_particles",1)
    o.magnification.value=min(o.magnification.available_values,key=lambda v:abs(v.nominal-8300)); o.intensity=.7; f.defocus=-16e-6
    def im(): r=m.acquisition.acquire_camera_image(CameraType.BM_CETA,N,.3); return np.asarray(r.data,float),r.metadata.binary_result.pixel_size.x*1e9,np.array(json.loads(cfg.get_value("twin.mtruth"))["last"]["centre_nm"])
    b,px,c=im()
    for _ in range(7):
        d=np.array([45000-1250,20000.])-c
        if abs(d[0])<150: break
        q=st.position; st.absolute_move(StagePosition(x=q.x+d[0]/.85*1e-9,y=q.y+d[1]/.85*1e-9)); b,px,c=im()
    print("camera: true edge %.0f"%(45000-c[0]),"ramp",np.round(ramp(b,px,0)))
R=pickle.load(open(H+"rate.pkl","rb")); ra,ou=R["rate"],R["out"]; L=pickle.load(open(H+"log.pkl","rb"))[-1]
print("base frame: min/max %.3f"%(ra.min()/ra.max()),"column of 4x4 means",np.round(ra.reshape(4,256,4,256).mean((1,3))/ra.max(),2).tolist()); print("ramp of base",ramp(ra.astype(float),px,0),"ramp of drawing",np.round(ramp(L["image"].astype(float),px,0)),"ramp of product",np.round(ramp(ou.astype(float),px,0)),"centre used",L["c"])
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
fig,ax=plt.subplots(1,3,figsize=(18,6)); [A.imshow(i) for A,i in zip(ax,(ra,L["image"],ou))]; fig.savefig(O+"rate.png",dpi=40)
