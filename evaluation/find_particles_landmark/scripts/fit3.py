"""Exhaustive fit of one corner picture: every drawing pattern of the view grid times every phase of the live-map grid."""
from fit2 import *
G2=g1[::2]; H2=H0[::2]
def rough(q):
    """view centre from a smooth picture of the rounded window"""
    ok=np.isfinite(q); L=mesh((41500,41500),4600,200.); best=None
    def c(P):
        x=np.abs(P[:,0,None,None]+GX[None])-HALF+RAD; y=np.abs(P[:,1,None,None]+GY[None])-HALF+RAD; sd=np.hypot(np.maximum(x,0),np.maximum(y,0))+np.minimum(np.maximum(x,y),0)-RAD; return np.abs(np.clip(.35-sd/1300.,0,1)-q)[:,ok].mean(1)
    for h,s in ((4600,200.),(150,30.)):
        v=batch(c,L,300); P=L[v.argmin()]; L=mesh(P,150,30.)
    return P
def patterns(X):
    n=inside(X[:,0,None,None]+K[None,None]*CC,X[:,1,None,None]+K[None,:,None]*CC)>.5; _,i=np.unique(n.reshape(len(X),-1),axis=0,return_inverse=True); i=i.ravel(); return np.array([X[i==j].mean(0) for j in range(i.max()+1)]),np.bincount(i)
def full(q,guess,half=500,top=8):
    ok=np.isfinite(q); ok2=ok[::2,::2]; q2=q[::2,::2]; R,_=patterns(mesh(guess,half,20.))
    A=batch(Apic,R); d=A-q; viol=(d[:,ok]<-.04).mean(1); keep=np.nonzero(viol<.004+viol.min())[0]
    E=mesh((0,0),500,50.); hx=np.clip(1-np.abs((G2[None,:,None]-E[:,0,None,None])/CM-K2),0,1); hy=np.clip(1-np.abs((G2[None,:,None]-E[:,1,None,None])/CM-K2),0,1); hxT=hx.transpose(0,2,1); C=[]
    for j in keep:
        P=R[j]; n=inside(P[0]+E[:,0,None,None]+K2[None,None]*CM,P[1]+E[:,1,None,None]+K2[None,:,None]*CM); B=(hy@n)@hxT; c=np.minimum(((A[j][::2,::2]*B-q2)[:,ok2]/.05)**2,9).mean(1); i=c.argmin(); C.append((c[i],j,i))
    C.sort(); out=[]
    for c0,j,i in C[:top]:
        P=R[j]; e=E[i]
        for h,s in ((45,9.),(9,3.)):
            EE=mesh(e,h,s); c=batch(lambda z:cst(A[j]*Bpic(P,z),q,ok),EE); e=EE[c.argmin()]
        B=Bpic(P,e[None])[0]; out.append((c.min(),P,e,B))
    out.sort(key=lambda t:t[0]); return out,len(R),len(keep)
def region(q,B,X):
    ok=np.isfinite(q); return batch(lambda z:cst(Apic(z)*B,q,ok),X)
if __name__=="__main__":
    L=pickle.load(open(O+"corner.pkl","rb")); 
    for s,tr,MP,q,tv,c0,r0,k in L:
        if np.nanmean(q<.5)<.12 or np.nanmean(q[:14]<.5)<.02: continue
        t=time.time(); g=rough(q); out,nR,nk=full(q,g); X=mesh(out[0][1],150,6.); c=region(q,out[0][3],X); good=X[c<c.min()+.01]; 
        print(s,"view",np.round(tv),"rough off",np.round(g-tv),"patterns",nR,nk,"misfits",[round(float(o[0]),3) for o in out[:4]],"error",np.round(out[0][1]-tv,1),"-> range centre",np.round(good.mean(0)-tv),"size",np.ptp(good,0),"%.1f s"%(time.time()-t),flush=True)
