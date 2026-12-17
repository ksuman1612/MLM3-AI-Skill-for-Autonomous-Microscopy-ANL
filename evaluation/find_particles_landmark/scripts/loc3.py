"""True start position from the copper window, with bisection of the blurred edge. Compare with ground truth (printing only)."""
import sys,json,time,numpy as np
sys.path.insert(0,"runs/scratch")
import walk as w
from walk import *
w.SC=SC=.9987*1.0012
G=np.arange(-3300,3300,10.); TT=np.arange(-2000,2001,80.)
STEP=1047.1; TAB=np.array([[28,59,101,208,330,509,638,811,962,1040],[94,116,146,218,293,382,431,479,504,512]],float)   # calibration: edge past the step -> drawn middle
TAB=np.c_[[-20,60],TAB]
def ramp(b,px,ax,full=False):
    """inner and outer end (nm from the view centre, specimen axis ax) of the blurred copper edge, from a fit of a linear ramp"""
    from scipy.optimize import least_squares
    b=nd.map_coordinates(b,[V*F+(N-1)/2,U*F+(N-1)/2],order=1,mode="nearest"); s,t=np.meshgrid(G,np.arange(-2400,2401,20.)); x,y=(s,t) if ax==0 else (t,s)
    uu=x*np.cos(T)-y*np.sin(T); vv=x*np.sin(T)+y*np.cos(T); q=nd.map_coordinates(b,[-vv/px/SC+(N-1)/2,uu/px/SC+(N-1)/2],order=1,cval=np.nan)
    with np.errstate(all="ignore"): p=np.nanmedian(q,0)
    ok=np.isfinite(p); g,p=G[ok],p[ok]; hi=np.median(p[p>.8*np.percentile(p,95)]) if p.max()>0 else 1; p=p/hi; i=np.nonzero(p>.5)[0]
    if len(i)<25 or p[-8:].max()>.1: return None
    z0=g[i[-1]]; f=lambda v:np.clip((v[0]+v[1]/2-g)/v[1],0,1)-p; w=abs(g-z0)<1300
    r=least_squares(lambda v:f(v)[w],[z0,1000.],x_scale=[100,100],loss="soft_l1",f_scale=.03).x
    return (r[0]-r[1]/2,r[0]+r[1]/2) if not full else (r,g,p)
if __name__=="__main__":
    SEEDS=[int(v) for v in sys.argv[1:]] or [1,2,3,4]
    with twin.fresh(7617,"runs/p7.log"):
        m=skills.connect(7617); cfg=skills._cfg(m); o=m.optics; f=o.focusing.tem; st=m.specimen.stage; R=[]
        for s in SEEDS:
            skills.prepare(m,"find_particles",s); i0=o.intensity; o.magnification.value=min(o.magnification.available_values,key=lambda v:abs(v.nominal-8300)); o.intensity=.7; f.defocus=-16e-6
            def im():
                r=m.acquisition.acquire_camera_image(CameraType.BM_CETA,N,.3); return np.asarray(r.data,float),r.metadata.binary_result.pixel_size.x*1e9
            def truth(): return np.array(json.loads(cfg.get_value("twin.mtruth"))["last"]["centre_nm"])
            t0=time.time(); a,px=im(); c0=truth(); S_=dict(pa=prep(a),tr=np.zeros(2),n=1,low=9e9,b=a); p=st.position; r0=np.array([p.x,p.y])*1e9
            def step(d):
                d=np.asarray(d,float); q=st.position; st.absolute_move(StagePosition(x=q.x+d[0]/.85*1e-9,y=q.y+d[1]/.85*1e-9)); b,_=im(); pb=prep(b); sh,k=shift(S_["pa"],pb,pix(d,px)); S_["tr"]=S_["tr"]+spec(sh,px); S_.update(pa=pb,b=b,n=S_["n"]+1,low=min(S_["low"],k))
            def go(target,tol=900):
                for _ in range(16):
                    d=np.asarray(target)-(r0+S_["tr"]); L=abs(d).max()
                    if L<tol: return
                    step(d*min(1,4600/L))
            pos=[0,0]; wid=[0,0]
            def find(ax):
                for k in range(8):
                    e=ramp(S_["b"],px,ax); d=np.zeros(2)
                    if e is None: d[ax]=1800; step(d); continue
                    mid=(e[0]+e[1])/2; print('   ax',ax,'mid %.0f width %.0f true %.0f'%(mid,e[1]-e[0],45000-truth()[ax]),flush=True); j=int(np.floor((mid-60)/STEP)); x=mid-j*STEP; ex=float(np.interp(x,TAB[1],TAB[0]))
                    if ex<330 and -1<j<3: pos[ax]=45000-(j*STEP+ex)-S_["tr"][ax]; wid[ax]=ex; return
                    print('   ax',ax,'ramp mid %.0f width %.0f'%(mid,e[1]-e[0]),'step',j,'past %.0f'%ex,'| true edge %.0f'%(45000-truth()[ax]),flush=True)
                    d[ax]=(j-1)*STEP+ex-120 if j>=1 else ex-120-STEP*(1-j); step(d)
                pos[ax]=wid[ax]=np.nan
            go((36000,36000)); go((43200,36000)); find(0); go((39500,39000)); go((36000,43200)); find(1)
            if not np.isfinite(pos).all(): break
            c=truth(); err=np.array(pos)-c0; nout=S_["n"]; R.append(err); tout=time.time()-t0
            print("start %d stage error %5.0f %5.0f | position from copper, error: %6.1f %6.1f nm (past step %.0f %.0f) | tracking error %5.1f %5.1f | weakest match %.0f | %d images %.0f s"%(s,*(c0-r0),*err,*wid,*(S_["tr"]-(c-c0)),S_["low"],nout,tout),flush=True)
            r0=np.array(pos); go(np.array([p.x,p.y])*1e9,300); d=np.array([p.x,p.y])*1e9-(r0+S_["tr"]); step(d); print("    back at the start: estimated minus true position",np.round(r0+S_["tr"]-truth(),1),"| distance from the wanted point",np.round(truth()-np.array([p.x,p.y])*1e9),"| %d images %.0f s"%(S_["n"],time.time()-t0),flush=True); o.intensity=i0
        R=np.array(R); print("mean",np.nanmean(R,0).round(1),"sd",np.nanstd(R,0).round(1))
