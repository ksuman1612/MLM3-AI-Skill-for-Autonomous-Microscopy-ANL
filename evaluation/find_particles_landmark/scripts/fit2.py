"""Fit one corner picture: view centre P and the unknown phase of the live map's grid."""
from corner import *
H0=hats(0,CC)
def Apic(P):
    n=inside(P[:,0,None,None]+K[None,None]*CC,P[:,1,None,None]+K[None,:,None]*CC); return np.einsum("yj,njk,xk->nyx",H0,n,H0,optimize=True).astype(np.float32)
K2=np.arange(-5,6)
def Bpic(P,E):
    """map pictures for one view centre P and phases E (n,2): grid nodes at P+E+k*CM"""
    n=inside(P[0]+E[:,0,None,None]+K2[None,None]*CM,P[1]+E[:,1,None,None]+K2[None,:,None]*CM)
    hx=np.clip(1-np.abs((g1[None,:,None]-E[:,0,None,None])/CM-K2),0,1); hy=np.clip(1-np.abs((g1[None,:,None]-E[:,1,None,None])/CM-K2),0,1)
    return np.einsum("nyj,njk->nyk",hy,n)@hx.transpose(0,2,1)
def cst(r,q,ok): return np.minimum(((r-q)[:,ok]/.02)**2,9).mean(1)
def batch(fn,X,n=500): return np.concatenate([fn(X[i:i+n]) for i in range(0,len(X),n)])
def fit(q,guess,half=700,keep=6):
    ok=np.isfinite(q); X=mesh(guess,half,50.); bad=[];
    def v(P):
        A=Apic(P); d=(A-q)[:,ok]; return np.c_[(d<-.03).mean(1),np.maximum(d,0).mean(1)]
    V=batch(v,X); sc=V[:,0]*60+V[:,1]; best=(9e9,None,None); E0=mesh((0,0),500,50.)
    for P in X[np.argsort(sc)[:keep]]:
        E=E0; span=((None,None),(50,12.5))
        for it in range(3):
            A=Apic(P[None])[0]
            for h,s in (((500,50.),(48,12.)) if it==0 else ((48,12.),)):
                EE=mesh(e if h<500 else (0,0),h,s); c=batch(lambda z:cst(A*Bpic(P,z),q,ok),EE); e=EE[c.argmin()]
            # move P while the map stays where it is in the picture
            for h,s in ((90,15.),(20,4.)):
                XX=mesh(P,h,s); B=Bpic(P,e[None])[0]; c=batch(lambda z:cst(Apic(z)*B,q,ok),XX); g=XX[c<c.min()+.002]; P=g.mean(0); cm=c.min()
        if cm<best[0]: best=(cm,P,e,B)
    return best
if __name__=="__main__":
    L=pickle.load(open(O+"corner.pkl","rb")); 
    for s,tr,MP,q,tv,c0,r0,k in L:
        if np.nanmean(q<.5)<.12 or np.nanmean(q[:14]<.5)<.02: continue
        # rough view centre from the straight parts and the area of copper
        rng=np.random.default_rng(1); t=time.time(); g=tv+rng.uniform(-400,400,2); c,P,e,B=fit(q,g); X=mesh(P,150,10.); ok=np.isfinite(q); cc=batch(lambda z:cst(Apic(z)*B,q,ok),X); good=X[cc<cc.min()+.004]
        print(s,"view",np.round(tv),"misfit %.3f"%c,"error",np.round(P-tv,1),"allowed range",np.ptp(good,0),"%.1f s"%(time.time()-t),flush=True)
