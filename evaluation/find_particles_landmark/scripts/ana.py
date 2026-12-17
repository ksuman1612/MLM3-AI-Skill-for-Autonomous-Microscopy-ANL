import sys,pickle,numpy as np,importlib.util
S="runs/scratch/"
sp=importlib.util.spec_from_file_location("fp",S+"fp/find_particles.py"); F=importlib.util.module_from_spec(sp); sp.loader.exec_module(F)
for W in pickle.load(open(S+"man/rec.pkl","rb")):
    for w in W:
        a=F.corner_misfit(w["q"],w["t"][None],w["off"])[0]; x="" 
        if a>.06:
            g=[(F.corner_misfit(w["q"],w["t"][None],np.array([i,j],float))[0],i,j) for i in range(-1800,1801,60) for j in range(-1800,1801,60)]; x="best map place %.3f at %d %d"%min(g)
        print(w["s"],"n",w["n"],"assumed map",np.round(w["off"]),"misfit at truth %.3f"%a,"| best %.3f"%w["fit"],np.round(w["best"]),"near %.0f"%w["near"],x)
