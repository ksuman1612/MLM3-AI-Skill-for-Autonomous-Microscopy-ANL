import pickle, numpy as np
from scipy import ndimage as nd
O="runs/scratch/man/"
def detect(img,px,thr,sm=1.0,close=2):
    """dark outline -> close small gaps -> fill; returns centre (px), length, width (nm), area, darkness"""
    a=nd.gaussian_filter(img/nd.uniform_filter(img,301),sm); m=np.median(a); s=1.4826*np.median(abs(a-m)); a=a-m
    st=nd.generate_binary_structure(2,1)
    L0=nd.binary_closing(np.pad(a<-thr*s,6),st,iterations=close)[6:-6,6:-6]; L,n=nd.label(nd.binary_fill_holes(L0)); out=[]
    for k,sl in enumerate(nd.find_objects(L),1):
        q=L[sl]==k; i,j=np.nonzero(q)
        if len(i)<8: continue
        C=np.cov(np.vstack([j,i]))+np.eye(2)/12; w=np.sqrt(12*np.linalg.eigvalsh(C))*px; out.append((j.mean()+sl[1].start,i.mean()+sl[0].start,w[1],w[0],len(i)*px*px,a[sl][q].mean()))
    return np.array(out).reshape(-1,6)
if __name__=="__main__":
    for s in (1,2):
        D=pickle.load(open(O+"s%d.pkl"%s,"rb")); px=D["px"]; cx,cy=D["centre"]; P=D["P"]; t=np.deg2rad(276.5)
        for d in (-4,-8,-16):
            for thr in (3.5,5,7):
                R=detect(D["im"][d],px,thr); u=(R[:,0]-2047.5)*px; v=-(R[:,1]-2047.5)*px; X=np.c_[cx+u*np.cos(t)+v*np.sin(t),cy-u*np.sin(t)+v*np.cos(t)]
                T=np.array([[p["x_nm"],p["y_nm"]] for p in P]); inb=(abs(X-[cx,cy])<3000).all(1); dm=np.hypot(*(X[:,None]-T[None]).transpose(2,0,1)); j=dm.argmin(1); g=inb&(dm.min(1)<40)
                off=np.median((T[j]-X)[g],0); X=X+off; dm=np.hypot(*(X[:,None]-T[None]).transpose(2,0,1)); j=dm.argmin(1); g=inb&(dm.min(1)<25)
                tin=(abs(T-[cx,cy])<3000).all(1); row=[]
                for mt in ("MgO","ZnO","Au"):
                    ids={i for i in range(len(P)) if tin[i] and P[i]["material"]==mt}; row.append("%s %d/%d"%(mt,len(ids&set(j[g])),len(ids)))
                print("start",s,"defocus",d,"thr",thr,"objects",inb.sum(),"real",g.sum(),"| seen:",*row,"| residual shift",off.round(0),"scatter %.0f nm"%np.median(dm.min(1)[g]),flush=True)
