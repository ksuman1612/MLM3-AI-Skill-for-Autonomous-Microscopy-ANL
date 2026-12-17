import sys,numpy as np
sys.path.insert(0,"./external/EDMORE/vendor/talos-twin")
from tem_twin3.multiscale import specimen as ms, engine, components, context
sp=ms.build("MgO_Au_ZnO_powder"); E=[c for c in dir(engine) if "ngine" in c]; print(E)
eng=getattr(engine,[c for c in E if c[0].isupper()][0])(sp)
o=dict(ht_kv=200.0,lam_nm=.00251,df_nm=-16000.0,Cs_nm=1.2e6,C5_nm=0.0,A1_nm=0.0,phiA1=0.0,A2_nm=0.0,phiA2=0.0,tau_mrad=[0.0,0.0],illum_rad=1e-5,delta_nm=5.0,obj_in=False,obj_r_mrad=10.0,obj_off_mrad=[0,0],tilt_rad=[0,0],orient_rad=0.0,mode="img")
CASES=[("base",{},(0,0)),("beam tilt 1 mrad",dict(tau_mrad=[1.,1.]),(0,0)),("beam tilt 10 mrad",dict(tau_mrad=[10.,10.]),(0,0)),("illum 1 mrad",dict(illum_rad=1e-3),(0,0)),("stage alpha .05 deg",{},(.05,0)),("stage alpha 1 deg",{},(1.,0)),("stage beta 1 deg",{},(0,1.))]
for nm,ch,sd in CASES:
  for D in (1106,1377,1685):
    c=(45000-D,20000)
    r=eng.image(dict(o,**ch),c,7148.37,1024,rot_rad=np.deg2rad(83.5),k3=-.002,truth=False,stage_deg=sd)
    I=r["image"]; w=r["window"]
    # vertical direction in image is roughly specimen x: average along rows, following the 6.5 degree turn
    N=1024; px=7148.37/N; T=np.deg2rad(-83.5); g=np.arange(-300,3000,50.); t=np.arange(-2000,2001,50.); s,tt=np.meshgrid(g,t); from scipy import ndimage as nd
    uu=s*np.cos(T)-tt*np.sin(T); vv=s*np.sin(T)+tt*np.cos(T); best=None
    for sg in (1,-1):
        q=np.median(nd.map_coordinates(I.astype(float),[-sg*vv/px+(N-1)/2,sg*uu/px+(N-1)/2],order=1),0)
        if q[-1]<.2*q[0]: best=q/np.median(q[:10])
    print(nm,"edge",45000-c[0],"y",c[1],w,"levels:",None if best is None else [int(g[np.nonzero(best>l)[0][-1]]) for l in (.9,.7,.5,.3,.1)],flush=True)
