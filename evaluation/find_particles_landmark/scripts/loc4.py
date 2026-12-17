"""True start position from the copper window, with bisection of the blurred edge. Compare with ground truth (printing only)."""
import sys,json,time,numpy as np
sys.path.insert(0,"runs/scratch")
import walk as w
from walk import *
w.SC=SC=.9987*1.0012
G=np.arange(-3300,3300,10.); TT=np.arange(-2000,2001,80.)
STEP=1047.1; TAB=np.array([[28,59,101,208,330,509,638,811,962,1040],[94,116,146,218,293,382,431,479,504,512]],float)   # calibration: edge past the step -> drawn middle
TAB=np.c_[[-20,60],TAB]
CC=1047.12
def costs(g,p):
    """misfit for each possible grid cell k of the edge (view-centred ramp k..k+1 steps) times a second ramp at a free place"""
    from scipy.optimize import least_squares
    i=np.nonzero(p>.5)[0]; h=g[i[-1]]; w=(g>h-1700)&(g<h+1700); gg,pp=g[w],p[w]; out={}
    for k in range(-3,4):
        if abs((k+.5)*CC-h)>1500: continue
        r1=np.clip(((k+1)*CC-gg)/CC,0,1); best=9e9
        for z in (h-600,h-200,h+200,h+600,h+1000):
            r=least_squares(lambda v:v[2]*r1*np.clip(.5+(v[0]-gg)/v[1],0,1)-pp,[z,1050.,1.],x_scale=[100,50,.1],bounds=([-9e3,950,.8],[9e3,1200,1.2])); best=min(best,2*r.cost/len(gg))
        out[k]=best/.0045**2
    return out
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
    SEEDS=[int(v) for v in sys.argv[1:] if v.isdigit()] or [1,2,3,4]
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
                E=np.arange(-9000,9000,2.)+45000-r0[ax]; C=np.zeros(len(E)); n=0      # candidate edge places relative to the start
                for k in range(16):
                    d=np.zeros(2); e=ramp(S_["b"],px,ax,True)
                    if e is None: d[ax]=1500; step(d); continue
                    q=costs(e[1],e[2]); cell=np.floor((E-S_["tr"][ax])/CC); C+=np.array([min(q.get(int(v),400.),400.) for v in range(-60,61)])[np.clip(cell+60,0,120).astype(int)]; n+=1
                    ok=E[C<C.min()+3]; lo,hi=ok.min(),ok.max(); true=45000-c0[ax]
                    if "-v" in sys.argv: print("   ax",ax,"cells",{a:round(b,1) for a,b in q.items()},"true cell %.2f"%((true-S_["tr"][ax])/CC),"range %.0f..%.0f"%(lo-true,hi-true),flush=True)
                    if hi-lo<12: pos[ax]=45000-(lo+hi)/2; wid[ax]=n; return
                    d[ax]=(lo+hi)/2-CC-S_["tr"][ax]; step(d)
                pos[ax]=wid[ax]=np.nan
            go((36000,36000)); go((43200,36000)); find(0); go((39500,39000)); go((36000,43200)); find(1)
            if not np.isfinite(pos).all(): print('start',s,'edge not found',pos); o.intensity=i0; continue
            c=truth(); err=np.array(pos)-c0; nout=S_["n"]; R.append(err); tout=time.time()-t0
            print("start %d stage error %5.0f %5.0f | position from copper, error: %6.1f %6.1f nm (edge images %.0f %.0f) | tracking error %5.1f %5.1f | weakest match %.0f | %d images %.0f s"%(s,*(c0-r0),*err,*wid,*(S_["tr"]-(c-c0)),S_["low"],nout,tout),flush=True)
            r0=np.array(pos); go(np.array([p.x,p.y])*1e9,300); d=np.array([p.x,p.y])*1e9-(r0+S_["tr"]); step(d); print("    back at the start: estimated minus true position",np.round(r0+S_["tr"]-truth(),1),"| distance from the wanted point",np.round(truth()-np.array([p.x,p.y])*1e9),"| %d images %.0f s"%(S_["n"],time.time()-t0),flush=True); o.intensity=i0
        R=np.array(R); print("mean",np.nanmean(R,0).round(1),"sd",np.nanstd(R,0).round(1))
