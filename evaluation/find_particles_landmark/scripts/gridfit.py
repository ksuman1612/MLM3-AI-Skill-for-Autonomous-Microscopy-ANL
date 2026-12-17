import numpy as np
from scipy import ndimage as nd, optimize as op
H=45000.0      # half window (nm): 200 mesh grid, 125 um pitch, 35 um bars
def edges(a):
    """sub-pixel positions (col,row) where the intensity crosses half height, for the four sides of the bright window"""
    a=nd.gaussian_filter(a.astype(float),1.0); n=len(a); lo,hi=np.percentile(a,2),np.median(a[n//2-100:n//2+100,n//2-100:n//2+100]); b=(a-lo)/(hi-lo); mid=b>.5
    lab,_=nd.label(mid); w=lab==lab[n//2,n//2]; out=[]
    for ax in (0,1):
        B,W=(b,w) if ax==0 else (b.T,w.T); rows=np.nonzero(W.any(1))[0]; r0,r1=rows[0],rows[-1]; m=.14*(r1-r0)
        for r in range(int(r0+m),int(r1-m)):
            q=np.nonzero(W[r])[0]
            for j,d in ((q[0],-1),(q[-1],1)):
                if 2<j<n-3:
                    x=j+d*(B[r,j]-.5)/(B[r,j]-B[r,j+d]); out.append((x,r,ax,d) if ax==0 else (r,x,ax,d))
    return np.array(out,float)
def world(p,E,n,px):
    """params: centre x,y (nm), rotation, scale-1, k3, ks -> specimen coordinates of the edge points"""
    cx,cy,rot,sc,k3,ks=p; u=(E[:,0]-(n-1)/2)*px; v=-(E[:,1]-(n-1)/2)*px; r2=(u*u+v*v)/(n*px/2)**2; f=(1+sc)*(1+k3*r2); s=ks*r2
    x=f*(u*np.cos(s)-v*np.sin(s)); y=f*(u*np.sin(s)+v*np.cos(s)); c,q=np.cos(rot),np.sin(rot); return np.c_[cx+x*c-y*q,cy+x*q+y*c]
def fit(a,px,rot0,fixed=None):
    n=len(a); E=edges(a); keep=np.ones(len(E),bool)
    def res(p,E):
        p=p if fixed is None else np.r_[p[:2],fixed]; W=world(p,E,n,px); k=abs(W[:,0])>abs(W[:,1]); return np.where(k,abs(W[:,0]),abs(W[:,1]))-H
    x=np.array([0,0,rot0,0,0,0.]) if fixed is None else np.zeros(2); xs=np.array([1e3,1e3,.01,.01,.01,.01])[:len(x)]
    for it in range(6):                                  # least squares, then drop outliers (dirt, rounded corners)
        r=op.least_squares(res,x,x_scale=xs,args=(E[keep],)); x=r.x; q=res(x,E); s=1.4826*np.median(abs(q[keep]-np.median(q[keep]))); keep=abs(q)<max(4*s,15)
    return x,np.std(q[keep]),int(keep.sum())
def fit8(a,px,rot0):
    """free fit: centre, rotation, scale, barrel, spiral, stretch, shear -> centre (nm), all params, scatter"""
    n=len(a); E=edges(a)
    def W2(p): W=world(p[:6],E,n,px)-p[:2]; return np.c_[p[0]+W[:,0]*(1+p[6])+W[:,1]*p[7],p[1]+W[:,1]*(1-p[6])+W[:,0]*p[7]]
    def res(p,K):
        W=W2(p)[K]; k=abs(W[:,0])>abs(W[:,1]); return np.where(k,abs(W[:,0]),abs(W[:,1]))-H
    x=np.array([0,0,rot0,0,0,0,0,0.]); K=np.ones(len(E),bool); A=np.ones(len(E),bool)
    for it in range(8):
        r=op.least_squares(res,x,x_scale=[1e3,1e3]+[.01]*6,args=(K,)); x=r.x; W=W2(x); t=np.minimum(abs(W[:,0]),abs(W[:,1])); q=res(x,A); K=(t<36000)&(abs(q)<max(4*np.std(q[K]),15))
    return x[:2],x,np.std(q[K])
