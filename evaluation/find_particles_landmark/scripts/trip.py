"""Jump to the copper corner, find the true position there, come back with tracking. Truth only printed."""
from fit3 import *
BAD=.12
def nodes(X,c): return inside(X[:,0,None,None]+c[0]+K[None,None]*CC,X[:,1,None,None]+c[1]+K[None,:,None]*CC)>.5
if __name__=="__main__":
    SEEDS=[int(v) for v in sys.argv[1:] if v.isdigit()]; LOG=[]; VB="-v" in sys.argv
    with twin.fresh(7617,"runs/p7.log"):
        m=skills.connect(7617); cfg=skills._cfg(m); o=m.optics; f=o.focusing.tem; st=m.specimen.stage; R=[]
        for s in SEEDS:
            skills.prepare(m,"find_particles",s); i0=o.intensity; o.magnification.value=min(o.magnification.available_values,key=lambda v:abs(v.nominal-8300)); o.intensity=.7; f.defocus=-16e-6; t0=time.time(); tf=0; npic=0
            def truth(): return np.array(json.loads(cfg.get_value("twin.mtruth"))["last"]["centre_nm"])
            def im():
                global npic
                npic+=1; r=m.acquisition.acquire_camera_image(CameraType.BM_CETA,N,.3); return np.asarray(r.data,float),r.metadata.binary_result.pixel_size.x*1e9
            def move(d,n=1):
                for _ in range(n): q=st.position; st.absolute_move(StagePosition(x=q.x+d[0]/n/.84*1e-9,y=q.y+d[1]/n/.84*1e-9))
            p0=st.position; r0=np.array([p0.x,p0.y])*1e9
            move(np.array([42200.,42200.])-r0,9); tj=time.time()-t0
            # get the corner into view
            for k in range(12):
                a,px=im(); q=square(a,px); dark=np.nanmean(q<.5) if a.max()>500 else 1.
                if dark>.9: move((-3500,-3500)); continue
                ex=np.nanmedian(q[2:14],0); ey=np.nanmedian(q[:,2:14],1); dx=g1[np.nonzero(ex<.5)[0][0]]-2500 if (ex<.5).any() else 3500.; dy=g1[np.nonzero(ey<.5)[0][0]]-2500 if (ey<.5).any() else 3500.
                if VB: print("   look",k,"true",np.round(truth()),"dark %.2f"%dark,"move",dx,dy,flush=True)
                if max(abs(dx),abs(dy))<900: break
                move((dx,dy))
            tl=time.time()-t0; tr=np.zeros(2); pa=prep(a); X=None; C=0; cq=truth(); X0=None; low=9e9; good=None
            for k in range(14):
                t=time.time(); ok=np.isfinite(q)
                if good is None: g=rough(q); out,nR,nk=full(q,g)
                else: out,nR,nk=full(q,good.mean(0)+tr,float(np.clip(np.ptp(good,0).max()/2+30,40,500)))
                c,P,e,B=out[0]
                if c<BAD:
                    if X is None: X=mesh(P-tr,420,4.); C=np.zeros(len(X))
                    act=C<C.min()+.02; cc=np.full(len(X),9.); cc[act]=region(q,B,X[act]+tr); C=C+cc; good=X[C<C.min()+.003]
                elif X is not None:      # mixed live maps: only use that bright points cannot lie on copper
                    act=C<C.min()+.02; cc=np.full(len(X),9.); cc[act]=batch(lambda z:9*((Apic(z)-q)[:,ok]<-.04).mean(1),X[act]+tr); C=C+cc; good=X[C<C.min()+.003]
                tf+=time.time()-t
                if VB: print("   picture",k+1,"misfit %.3f"%c,"error",None if good is None else np.round(good.mean(0)-cq,1),"size",None if good is None else np.ptp(good,0),"tracking",np.round(tr-(truth()-cq),1),flush=True)
                if good is not None and np.ptp(good,0).max()<=20: break
                if X is None: a,_=im(); q=square(a,px); pb=prep(a); sh,kk=shift(pa,pb,(0,0),60); tr=tr+spec(sh,px); pa=pb; continue      # the twin's live map was late: same place again
                rng=np.random.default_rng(k); S1=good[rng.permutation(len(good))[:100]]; best=(9e9,None)
                for dd in rng.uniform(-700,700,(90,2)):
                    v=0
                    for z in (.9,1.,1.1):      # the stage travels about 10 % more or less than expected
                        _,n=np.unique(nodes(S1,tr+(dd-tr)*z).reshape(len(S1),-1),axis=0,return_counts=True); v+=(n*n).sum()
                    if v<best[0]: best=(v,dd)
                move(best[1]-tr); a,_=im(); q=square(a,px); pb=prep(a); sh,kk=shift(pa,pb,pix(best[1]-tr,px),200); low=min(low,kk); tr=tr+spec(sh,px); pa=pb
            pos=good.mean(0)+tr; e1=pos-truth(); n1=npic; t1=time.time()-t0
            for k in range(20):
                d=r0-pos; L=abs(d).max()
                if L<250: break
                d=d*min(1,4500/L); move(d); a,_=im(); pb=prep(a); sh,kk=shift(pa,pb,pix(d,px),300); low=min(low,kk); pos=pos+spec(sh,px); pa=pb
            e=pos-truth(); R.append(e); print("start %d | at the corner: error %6.1f %6.1f nm, %d pictures %.0f s (jump %.0f, look %.0f, fitting %.0f) | back: error %6.1f %6.1f nm, off target %4.0f %4.0f, weakest match %.0f, %d pictures %.0f s"%(s,*e1,n1,t1,tj,tl-tj,tf,*e,*(truth()-r0),low,npic,time.time()-t0),flush=True); o.intensity=i0
        R=np.array(R); print("mean",R.mean(0).round(1),"sd",R.std(0).round(1))
