import pickle, numpy as np
from scipy import ndimage as nd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
O="runs/scratch/man/"
def tie(D,d,reg=2e-3):
    a=(D["im"][-d]/nd.gaussian_filter(D["im"][-d],300)-D["im"][d]/nd.gaussian_filter(D["im"][d],300))
    n=a.shape[0]; k=np.fft.fftfreq(n,D["px"]); k2=k[:,None]**2+np.fft.rfftfreq(n,D["px"])[None]**2
    lam=.00251; s=np.sin(np.pi*lam*d*1e3*k2); F=np.fft.rfft2(a); return np.fft.irfft2(F*s/(s*s+reg),a.shape)/4
for s in (1,2):
    D=pickle.load(open(O+"s%d.pkl"%s,"rb")); px=D["px"]; cx,cy=D["centre"]; P=D["P"]; xy=np.array([[p["x_nm"]-cx,p["y_nm"]-cy] for p in P]); dia=np.array([p["equivalent_diameter_nm"] for p in P])
    ph=tie(D,4); b=ph.reshape(1024,4,1024,4).mean((1,3)); b=b-nd.gaussian_filter(b,60); q=px*4; best=(0,)
    for fl in (1,-1):
        for sg in (1,-1):
            for an in np.arange(0,360,.5):
                t=np.deg2rad(an); u=xy[:,0]*np.cos(t)-xy[:,1]*np.sin(t); v=sg*(xy[:,0]*np.sin(t)+xy[:,1]*np.cos(t))
                i=np.round(v/q+511.5).astype(int); j=np.round(u/q+511.5).astype(int); ok=(i>=0)&(i<1024)&(j>=0)&(j<1024); c=b[i[ok],j[ok]].mean()/b.std()
                if abs(c)>abs(best[0]): best=(c,an,sg)
        break
    print("seed",s,"transform: mean signal at true particles %.2f std, angle %.1f flip %d"%best)
    c,an,sg=best; t=np.deg2rad(an); U=lambda x,y:((x*np.cos(t)-y*np.sin(t))/px+2047.5, sg*(x*np.sin(t)+y*np.cos(t))/px+2047.5)
    fig,ax=plt.subplots(2,3,figsize=(21,14)); w=slice(1700,2300)
    for A,(nm,img) in zip(ax.flat,[("in focus",D["im"][0]),("-2 um",D["im"][-2]),("-4 um",D["im"][-4]),("-8 um",D["im"][-8]),("-16 um",D["im"][-16]),("phase map from +-4 um",np.sign(c)*ph)]):
        g=nd.gaussian_filter(img,1)[w,w]; A.imshow(g,cmap="gray",vmin=np.percentile(g,.5),vmax=np.percentile(g,99.5)); A.set_title(nm); A.axis("off")
        for p,(x,y) in zip(P,xy):
            uu,vv=U(x,y); uu-=1700; vv-=1700
            if 0<uu<600 and 0<vv<600: A.plot(uu,vv,".",ms=5,color={"MgO":"cyan","Au":"gold","ZnO":"magenta"}[p["material"]])
    fig.tight_layout(); fig.savefig(O+"view_s%d.png"%s,dpi=55); plt.close(fig)
