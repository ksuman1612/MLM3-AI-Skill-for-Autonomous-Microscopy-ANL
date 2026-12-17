import pickle,numpy as np,importlib.util
S="runs/scratch/"
sp=importlib.util.spec_from_file_location("fp",S+"fp/find_particles.py"); F=importlib.util.module_from_spec(sp); sp.loader.exec_module(F)
for W in pickle.load(open(S+"man/rec.pkl","rb")):
    for w in W:
        if w["fit"]>.1: continue
        X=F.square(w["t"],40,4.); c=F.corner_misfit(w["q"],X,w["off"]); f=F.map_place(w["q"],w["t"][None],w["off"]); X2=F.corner_misfit(w["q"],X,f[1]); g=X[X2<X2.min()+.015]-w["t"]
        print(w["s"],"map",np.round(w["off"]),"best %.3f truth %.3f"%(w["fit"],F.corner_misfit(w["q"],w["t"][None],w["off"])[0]),"| refit at truth %.3f map moved"%f[0],np.round(f[1]-w["off"]),"allowed x",g[:,0].min(),g[:,0].max(),"y",g[:,1].min(),g[:,1].max(),"tilt %.3f"%np.rad2deg(w["tm"] or 0))
