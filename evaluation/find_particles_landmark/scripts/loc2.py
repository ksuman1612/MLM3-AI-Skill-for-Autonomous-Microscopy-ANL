"""True start position from the copper window, with bisection of the blurred edge. Compare with ground truth (printing only)."""
import sys,json,time,numpy as np
sys.path.insert(0,"runs/scratch")
import walk as w
from walk import *
w.SC=SC=.9987*1.0012
G=np.arange(-3300,3300,10.); TT=np.arange(-2000,2001,80.)
CC=[None]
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
                for _ in range(6):                         # walk outwards until the edge is well inside the view
                    e=ramp(S_["b"],px,ax); print("   find",ax,"est",np.round(r0+S_["tr"]),"true",np.round(truth()),"ramp",None if e is None else np.round(e),"dark %.2f"%(S_["b"]<.3*np.median(a)).mean(),"match %.0f"%S_["low"],flush=True)
                    if e and (e[0]+e[1])/2<1700: break
                    d=np.zeros(2); d[ax]=1800 if not e else (e[0]+e[1])/2-900; step(d)
                lo,hi=-9e9,9e9
                for k in range(8):                         # c0 lies in [lo,hi]; move a ramp end into the middle of the interval
                    e=ramp(S_["b"],px,ax)
                    if e is None: print("   lost",ax,k,np.round(truth()),lo,hi); break
                    lo=max(lo,45000-e[1]-S_["tr"][ax]); hi=min(hi,45000-e[0]-S_["tr"][ax])
                    print("     k",k,"ramp %.0f %.0f width %.0f"%(e[0],e[1],e[1]-e[0]),"true edge %.0f"%(45000-truth()[ax]),"interval %.0f"%(hi-lo),flush=True)
                    if hi-lo<16: break
                    mid=(lo+hi)/2; ends=[45000-e[1]-S_["tr"][ax],45000-e[0]-S_["tr"][ax]]; z=min(ends,key=lambda v:abs(v-mid)); d=np.zeros(2); d[ax]=z-mid; step(d)
                pos[ax],wid[ax]=(lo+hi)/2,hi-lo
            go((36000,36000)); go((41500,36000)); find(0); go((39500,39000)); go((36000,41500)); find(1)
            c=truth(); err=np.array(pos)-c0; nout=S_["n"]; R.append(err); tout=time.time()-t0
            print("start %d stage error %5.0f %5.0f | position from copper, error: %6.1f %6.1f nm (interval %.0f %.0f) | tracking error %5.1f %5.1f | weakest match %.0f | %d images %.0f s"%(s,*(c0-r0),*err,*wid,*(S_["tr"]-(c-c0)),S_["low"],nout,tout),flush=True)
            r0=np.array(pos); go(np.array([p.x,p.y])*1e9,300); d=np.array([p.x,p.y])*1e9-(r0+S_["tr"]); step(d); print("    back at the start: estimated minus true position",np.round(r0+S_["tr"]-truth(),1),"| distance from the wanted point",np.round(truth()-np.array([p.x,p.y])*1e9),"| %d images %.0f s"%(S_["n"],time.time()-t0),flush=True); o.intensity=i0
        R=np.array(R); print("mean",np.nanmean(R,0).round(1),"sd",np.nanstd(R,0).round(1))
