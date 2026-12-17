"""What does the sample look like at low magnification? Any landmark (grid bar, film hole, edge)?"""
import numpy as np, pickle
from factory import twin
from mlm3 import skills
from autoscript_tem_microscope_client.enumerations import CameraType
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
O="runs/scratch/man/"
with twin.fresh(7617,"runs/p7.log"):
    m=skills.connect(7617); fig,ax=plt.subplots(2,5,figsize=(25,10))
    for r,t in enumerate(("find_particles","raster_count")):
        skills.prepare(m,t,1); mags=sorted(m.optics.magnification.available_values,key=lambda v:v.nominal)
        if r==0: print(len(mags),[(int(v.nominal),str(v.magnification_sub_mode)[-3:]) for v in mags][:24])
        low=[v for v in mags if v.nominal<8300][::-1] or mags
        i0=m.optics.intensity
        for k,v in enumerate([mags[j] for j in np.linspace(0,max(len(low)-1,4),5).astype(int)]):
            try:
                m.optics.magnification.value=v; best=None
                for I in (i0,.7,.9):
                    m.optics.intensity=I; im=m.acquisition.acquire_camera_image(CameraType.BM_CETA,512,.2); a=np.asarray(im.data,float); b=a.reshape(8,64,8,64).mean((1,3)); e=b.min()/max(b.max(),1)
                    if best is None or e>best[0]: best=(e,I,a,im.metadata.binary_result.pixel_size.x*512e6)
                e,I,a,f=best; print(t,int(v.nominal),"field %.1f um C2 %.2f even %.2f mean %.0f contrast %.3f"%(f,I,e,a.mean(),a.std()/max(a.mean(),1)),flush=True); ax[r,k].imshow(a,cmap="gray",vmin=np.percentile(a,1),vmax=np.percentile(a,99)); ax[r,k].set_title("%s %dx, %.0f um"%(t,v.nominal,f)); ax[r,k].axis("off")
            except Exception as ex: print(t,int(v.nominal),"ERR",str(ex)[:120],flush=True)
        m.optics.intensity=i0
    fig.tight_layout(); fig.savefig(O+"lowmag.png",dpi=45)
