import sys,json,numpy as np,importlib.util,pickle
from factory import twin
from mlm3 import skills
from autoscript_tem_microscope_client.structures import StagePosition
S="runs/scratch/"
sp=importlib.util.spec_from_file_location("fp",S+"fp/find_particles.py"); F=importlib.util.module_from_spec(sp); sp.loader.exec_module(F)
D=[]
with twin.fresh(7617,"runs/p7.log"):
    m=skills.connect(7617); cfg=skills._cfg(m); skills.prepare(m,"find_particles",5); o=m.optics; o.magnification.value=min(o.magnification.available_values,key=lambda v:abs(v.nominal-8300)); o.intensity=.7; o.focusing.tem.defocus=-16e-6
    T=lambda: np.array(json.loads(cfg.get_value("twin.mtruth"))["last"]["centre_nm"])
    F.move(m,np.array([42200.,42200.]),9); im,px,q=F.find_corner(m); print("corner",T(),"tilt",m.specimen.stage.position.a)
    def show(nm,off=np.zeros(2)):
        im,px=F.grab(m,512,.3); q=F.to_specimen_axes(im,px); t=T(); best=min(((float(F.corner_misfit(q,t[None],off+np.array([a,b]))[0]),a,b) for a in range(-1500,1501,50) for b in range(-1500,1501,50))); print(nm,"true",np.round(t),"rough",np.round(F.rough_place(q)-t),"misfit at truth, map at view %.3f"%F.corner_misfit(q,t[None],off)[0],"| best map offset",best,"tilt deg %.4f"%np.rad2deg(m.specimen.stage.position.a),flush=True); D.append((q,t)); return t
    show("before"); 
    for deg in (.02,.1,.5): 
        m.specimen.stage.absolute_move(StagePosition(a=np.deg2rad(deg))); show("tilt %.2f"%deg); show("again")
pickle.dump(D,open(S+"man/dbg.pkl","wb"))
