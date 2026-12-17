import pickle,time,numpy as np,importlib.util
S="runs/scratch/"
sp=importlib.util.spec_from_file_location("fp",S+"fp/find_particles.py"); F=importlib.util.module_from_spec(sp); sp.loader.exec_module(F)
last=None
for W in pickle.load(open(S+"man/rec.pkl","rb")):
    for w in W:
        if last is not None and np.array_equal(last,w["q"],equal_nan=True): continue
        last=w["q"]; t=time.time(); x,c,e=F.candidates(w["q"]); t=time.time()-t
        if x is None: print(w["s"],"none"); continue
        i=np.abs(x-w["t"]).max(1).argmin(); g=x[c<c.min()+.02]; print(w["s"],"fit %.3f"%c.min(),"at truth %.3f"%c[i],"map",e,"rough",np.round(F.rough_place(w["q"])-w["t"]),"centre-true",np.round(g.mean(0)-w["t"]),"size",np.ptp(g,0),"%.1f s"%t,flush=True)
