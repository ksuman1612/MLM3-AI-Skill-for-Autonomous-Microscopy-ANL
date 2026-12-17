"""find_particles after the height and C2 tasks, as in the official order. Truth is used only for printing."""
import sys,json,time,importlib.util,numpy as np
from factory import twin
from mlm3 import skills
def load(p):
    sp=importlib.util.spec_from_file_location("k",p); F=importlib.util.module_from_spec(sp); sp.loader.exec_module(F); return F
P=sys.argv[1]; port=int(sys.argv[2]); seeds=list(map(int,sys.argv[3:]))
with twin.fresh(port,"runs/p%d.log"%port):
    m=skills.connect(port); cfg=skills._cfg(m); met=lambda: {k:(round(v,3) if isinstance(v,float) else v) for k,v in json.loads(cfg.get_value("twin.metrics")).items() if not isinstance(v,(dict,list))}
    print("clean",met(),flush=True)
    for t in ("eucentric_height","center_c2_aperture"):
        F=load("skills/%s.py"%t)
        for s in seeds:
            p,tr=skills.prepare(m,t,s); ok,_=skills.check(m,t,p,tr,F.run(m,**p)); print(t,s,ok,flush=True)
    F=load(P)
    for s in seeds:
        par,truth=skills.prepare(m,"find_particles",s); print("before",met(),"stage z um %.2f a deg %.3f"%(m.specimen.stage.position.z*1e6,np.rad2deg(m.specimen.stage.position.a)),flush=True)
        p=m.specimen.stage.position; r0=np.array([p.x,p.y])*1e9; t=time.time(); res=F.run(m,**par); t=time.time()-t
        ok,c=skills.check(m,"find_particles",par,truth,res); d=res["diagnostics"]; tv=np.array(json.loads(cfg.get_value("twin.mtruth"))["last"]["centre_nm"])
        e=None if "view_minus_start_nm" not in d else np.round(np.array(d["view_minus_start_nm"])+r0-tv,1)
        cx,cy=truth["centre_nm"]; T=np.array([[q["x_nm"],q["y_nm"]] for q in skills._particles("MgO_Au_ZnO_powder",cx-3200,cy-3200,cx+3200,cy+3200)]); X=np.array(res["positions_nm"]).reshape(-1,2); best=None
        if len(X) and len(T):
            D=(T[None]-X[:,None]).reshape(-1,2); D=D[np.abs(D).max(1)<150]; H,a,b=np.histogram2d(D[:,0],D[:,1],bins=60,range=[[-150,150]]*2); i,j=np.unravel_index(H.argmax(),H.shape); c0=np.array([a[i]+2.5,b[j]+2.5]); best=(np.round(np.median(D[np.abs(D-c0).max(1)<8],0),1).tolist(),int(H.max()))
        print("start",s,"%.0f s"%t,ok,{k:round(v,3) for k,v in c.items() if isinstance(v,(int,float))},"position error",e,"| particles need shift by",best,"stage error left",np.round(tv-np.array([m.specimen.stage.position.x,m.specimen.stage.position.y])*1e9),"rot centre",met()["rotationCentre_mrad"],"| pictures",len(d["corner_pictures"]),d["corner_pictures"][-2:],{k:d.get(k) for k in ("weakest_match","last_match","focus_series_run","focus_rel_um","focus_ratio","beam_tilt_mrad","exposure_factor","intensity","final_evenness","seconds_locate","seconds_back")},flush=True)
    F=load("skills/raster_count.py")
    for s in seeds:
        par,tr=skills.prepare(m,"raster_count",s); ok,c=skills.check(m,"raster_count",par,tr,F.run(m,**par)); print("raster",s,ok,c,flush=True)
