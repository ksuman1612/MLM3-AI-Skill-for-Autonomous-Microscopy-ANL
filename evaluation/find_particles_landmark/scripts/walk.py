"""Walk diagonally from the start to the corner of the grid window with overlapping 8300x images, tracking travel from the particles.
Prints tracked versus true travel at every step and the copper edge positions versus their true value (45 um)."""
import sys,json,time,pickle,numpy as np
from scipy import ndimage as nd
from factory import twin
from mlm3 import skills
from autoscript_tem_microscope_client.enumerations import CameraType
from autoscript_tem_microscope_client.structures import StagePosition
N=1024; T=np.deg2rad(276.28); SC=.9987; K3=-.002; O="runs/scratch/man/"
def grid(n,px):
    c=(np.arange(n)-(n-1)/2); U,V=np.meshgrid(c,c); r2=(U*U+V*V)/(n/2)**2
    return U,V,r2
U,V,R2=grid(N,1); F=1-K3*R2                                   # ideal position f -> camera pixel (first order inverse)
def prep(a):
    b=nd.map_coordinates(a,[V*F+(N-1)/2,U*F+(N-1)/2],order=1,mode="nearest"); g=nd.gaussian_filter(b,12); k=g>.35*np.percentile(g,95); k=nd.binary_erosion(k,iterations=12,border_value=1)
    d=np.where(k,np.clip(b/np.maximum(g,1)-1,-.3,.3),0); return d-d[k].mean()*k if k.any() else d
def shift(a,b,guess,rad=260):
    """b content relative to a, in pixels (col,row): overlap-normalised correlation near the guess"""
    P=2*N; A=np.fft.rfft2(a,(P,P)); B=np.fft.rfft2(b,(P,P)); c=np.fft.irfft2(A*B.conj(),(P,P)); o=np.ones((N,N)); Oa=np.fft.rfft2(o,(P,P)); w=np.maximum(np.fft.irfft2(Oa*Oa.conj(),(P,P)),5000); c=np.fft.fftshift(c/np.sqrt(w)); gy,gx=np.mgrid[-N:N,-N:N]
    m=np.where((gx-guess[0])**2+(gy-guess[1])**2<rad*rad,c,-1e9); i,j=np.unravel_index(m.argmax(),m.shape); z=c[i-1:i+2,j-1:j+2]; s=lambda l,k,r:.5*(l-r)/(l-2*k+r)
    return np.array([j-N+s(z[1,0],z[1,1],z[1,2]),i-N+s(z[0,1],z[1,1],z[2,1])]),c[i,j]/np.std(m[m>-1e8])
def spec(d,px):  # pixel (col,row) displacement -> specimen nm
    u,v=d[0]*px*SC,-d[1]*px*SC; return np.array([u*np.cos(T)+v*np.sin(T),-u*np.sin(T)+v*np.cos(T)])
def pix(s,px):
    x,y=s; u=x*np.cos(T)-y*np.sin(T); v=x*np.sin(T)+y*np.cos(T); return np.array([u/px/SC,-v/px/SC])
if __name__=="__main__":
    with twin.fresh(7617,"runs/p7.log"):
        m=skills.connect(7617); cfg=skills._cfg(m); o=m.optics; f=o.focusing.tem; st=m.specimen.stage; D=[]
        for s in (1,3):
            skills.prepare(m,"find_particles",s); i0=o.intensity; o.magnification.value=min(o.magnification.available_values,key=lambda v:abs(v.nominal-8300)); o.intensity=.7; f.defocus=-16e-6
            def im():
                t=time.time(); r=m.acquisition.acquire_camera_image(CameraType.BM_CETA,N,.3); return np.asarray(r.data,float),r.metadata.binary_result.pixel_size.x*1e9,np.array(json.loads(cfg.get_value("twin.mtruth"))["last"]["centre_nm"]),time.time()-t
            a,px,c0,_=im(); pa=prep(a); p=st.position; x,y=p.x,p.y; tr=np.zeros(2); sx,sy=1,1; t0=time.time()
            for k in range(16):
                x+=5e-6; y+=5e-6; st.absolute_move(StagePosition(x=x,y=y)); b,px,c,ti=im(); pb=prep(b); d,q=shift(pa,pb,pix(np.array([4200.,4200.]),px)); step=spec(d,px); tr=tr+step; dark=(b<.3*np.median(a)).mean()
                print("start",s,"step",k,"true travel",np.round(c-c0),"tracking error nm",np.round(tr-(c-c0),1),"peak %.0f dark %.2f t %.1f"%(q,dark,ti),flush=True); D.append((s,k,b.astype(np.float32),px,c,tr.copy(),c0)); pa=pb
                if dark>.08: break
            o.intensity=i0; print("walk took %.0f s"%(time.time()-t0))
        pickle.dump(D,open(O+"walk.pkl","wb"))
