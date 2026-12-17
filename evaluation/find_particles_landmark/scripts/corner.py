"""True position from one corner of the copper window: walk there, then match pictures to a model of the drawn corner.
Ground truth is only printed or stored, never used."""
import sys,json,time,pickle,numpy as np
sys.path.insert(0,"runs/scratch")
import walk as w
from walk import *
w.SC=SC=.9999; CC=1047.12; CM=1042.47; HALF=45000.; RAD=6000.; MAPR=1392.
g1=np.arange(-3200,3201,100.); GX,GY=np.meshgrid(g1,g1)
def square(b,px):
    """camera picture -> specimen axes, every 100 nm, brightest level = 1"""
    b=nd.median_filter(nd.zoom(b,.5,order=1) if 0 else b.reshape(N//4,4,N//4,4).mean((1,3)),5); n=N//4
    uu=GX*np.cos(T)-GY*np.sin(T); vv=GX*np.sin(T)+GY*np.cos(T); c=uu/px/SC; r=-vv/px/SC; f=1-K3*(c*c+r*r)/(N/2)**2
    q=nd.map_coordinates(b,[(r*f+(N-1)/2-1.5)/4,(c*f+(N-1)/2-1.5)/4],order=1,cval=np.nan); return q/np.nanmedian(q[q>.85*np.nanpercentile(q,95)])
def inside(x,y):
    """1 in the open window, 0 on copper (rounded square)"""
    dx=np.abs(x)-HALF+RAD; dy=np.abs(y)-HALF+RAD; sd=np.hypot(np.maximum(dx,0),np.maximum(dy,0))+np.minimum(np.maximum(dx,dy),0)-RAD; return np.clip(.5-sd/4.,0,1)
K=np.arange(-6,7)
def hats(off,cc):
    """weights of the drawing nodes k*cc (relative to their own centre) at the picture points; off = view minus that centre"""
    return np.clip(1-np.abs((g1+off)[:,None]/cc-K[None]),0,1)
def model(P,M):
    """P (n,2) view centres, M (n,2) live-map centres -> (n,65,65) pictures"""
    n1=inside(P[:,0,None,None]+K[None,None]*CC,P[:,1,None,None]+K[None,:,None]*CC); n2=inside(M[:,0,None,None]+K[None,None]*CM,M[:,1,None,None]+K[None,:,None]*CM)
    H=hats(0,CC); d=P[0]-M[0]; Hx,Hy=hats(d[0],CM),hats(d[1],CM)
    return np.einsum("yj,njk,xk->nyx",H,n1,H,optimize=True)*np.einsum("yj,njk,xk->nyx",Hy,n2,Hx,optimize=True)
def cost(P,d,q,ok):
    """robust misfit of picture q for view centres P when the live map was drawn d nm before (view minus map centre)"""
    out=np.empty(len(P))
    for i in range(0,len(P),400):
        r=model(P[i:i+400],P[i:i+400]-d)[:,ok]-q[ok]; out[i:i+400]=np.minimum((r/.03)**2,9).sum(1)
    return out
def mesh(c,half,st):
    a=np.arange(-half,half+.1,st); return np.stack(np.meshgrid(c[0]+a,c[1]+a),-1).reshape(-1,2)
def locate(obs,start=None):
    """obs: list of (tr, d, q). Returns the candidate start offsets (view centre minus tr) that fit as well as the best."""
    L=obs[-1]
    if start is None:
        ok=np.isfinite(L[2]); P=mesh((41500,41500),3500,250.); c=cost(P,L[1],L[2],ok); start=P[c.argmin()]-L[0]
    for half,st in ((600,60.),(150,20.),(60,6.),(24,2.)):
        X=mesh(start,half,st); C=sum(cost(X+o[0],o[1],o[2],np.isfinite(o[2])) for o in obs); good=X[C<C.min()+25]; start=good.mean(0)
    return start,good,C.min()/sum(np.isfinite(o[2]).sum() for o in obs)
if __name__=="__main__":
    SEEDS=[int(v) for v in sys.argv[1:] if v.isdigit()]; LOG=[]
    with twin.fresh(7617,"runs/p7.log"):
        m=skills.connect(7617); cfg=skills._cfg(m); o=m.optics; f=o.focusing.tem; st=m.specimen.stage; R=[]
        for s in SEEDS:
            skills.prepare(m,"find_particles",s); i0=o.intensity; o.magnification.value=min(o.magnification.available_values,key=lambda v:abs(v.nominal-8300)); o.intensity=.7; f.defocus=-16e-6; t0=time.time(); tc=0
            def truth(): return np.array(json.loads(cfg.get_value("twin.mtruth"))["last"]["centre_nm"])
            def im(): r=m.acquisition.acquire_camera_image(CameraType.BM_CETA,N,.3); return np.asarray(r.data,float),r.metadata.binary_result.pixel_size.x*1e9
            def reading(): p=st.position; return np.array([p.x,p.y])*1e9
            a,px=im(); c0=truth(); r0=reading(); V=[dict(tr=np.zeros(2),p=prep(a),q=square(a,px))]; MAP=np.zeros(2); low=9e9; obs=[]
            def step(d):
                global MAP,low
                d=np.asarray(d,float); q=st.position; st.absolute_move(StagePosition(x=q.x+d[0]/.85*1e-9,y=q.y+d[1]/.85*1e-9)); b,_=im(); p=prep(b); sh,k=shift(V[-1]["p"],p,pix(d,px)); tr=V[-1]["tr"]+spec(sh,px); low=min(low,k)
                if abs(tr-MAP).max()>=MAPR: MAP=tr
                V.append(dict(tr=tr,p=p,q=square(b,px),map=MAP)); LOG.append((s,tr,MAP,V[-1]["q"],truth(),c0,r0,k))
            def edge(v,ax):
                """rough distance to the copper along an axis, from the strip farthest from the other bar"""
                q=v["q"] if ax==0 else v["q"].T; l=np.nanmedian(q[2:14],0); i=np.nonzero(l<.5)[0]; return g1[i[0]] if len(i) else None
            for k in range(22):
                e=[edge(V[-1],0),edge(V[-1],1)]; d=np.array([4300. if x is None else x-2700. for x in e]); 
                if abs(d).max()<600: break
                step(np.clip(d,-4300,4300))
            nw=len(V); start=None
            for k in range(9):
                v=V[-1]; obs.append((v["tr"],v["tr"]-v["map"],v["q"])); t=time.time(); start,good,c=locate(obs,start); tc+=time.time()-t; sz=np.ptp(good,0)
                if "-v" in sys.argv: print("   corner picture",k+1,"start error",np.round(start-c0,1),"range",sz,"misfit %.2f"%c,flush=True)
                if sz.max()<=16 and k>0: break
                # next view: the small shift whose picture would differ most among the remaining candidates
                rng=np.random.default_rng(k); best=(-1,None); S1=good[rng.permutation(len(good))[:60]]
                for dd in rng.uniform(-800,800,(80,2)):
                    u=inside((S1+v["tr"]+dd)[:,0,None,None]+K[None,None]*CC,(S1+v["tr"]+dd)[:,1,None,None]+K[None,:,None]*CC)>.5; n=len(np.unique(u.reshape(len(S1),-1),axis=0))
                    if n>best[0]: best=(n,dd)
                step(best[1])
            c=truth(); e=start-c0; R.append(e); print("start %d stage error %5.0f %5.0f | start position error %6.1f %6.1f nm | tracking error %5.1f %5.1f weakest %.0f | pictures: walk %d corner %d | %.0f s, of which fitting %.0f s"%(s,*(c0-r0),*e,*(V[-1]["tr"]-(c-c0)),low,nw,len(V)-nw+1,time.time()-t0,tc),flush=True)
            # back in one jump, then recognise the view from the pictures taken on the way out
            goal=r0-start
            for k in range(6):
                d=goal-V[-1]["tr"]
                if k and abs(d).max()<250: break
                q=st.position; st.absolute_move(StagePosition(x=q.x+d[0]/.84*1e-9,y=q.y+d[1]/.84*1e-9)); b,_=im(); p=prep(b); best=(0,None)
                for v in (V[:4] if k==0 else V[:2]+V[-1:]):
                    sh,kk=shift(v["p"],p,(0,0),850)
                    if kk>best[0]: best=(kk,v["tr"]+spec(sh,px))
                V.append(dict(tr=best[1],p=p,q=None,map=None)); print("    return",k+1,"match %.0f"%best[0],"position error",np.round(start+best[1]-truth(),1),"distance to goal",np.round(goal-best[1]),flush=True)
            print("    whole procedure %d pictures %.0f s"%(len(V),time.time()-t0),flush=True); o.intensity=i0; pickle.dump(LOG,open(O+"corner.pkl","wb"))
        R=np.array(R); print("mean",R.mean(0).round(1),"sd",R.std(0).round(1))
