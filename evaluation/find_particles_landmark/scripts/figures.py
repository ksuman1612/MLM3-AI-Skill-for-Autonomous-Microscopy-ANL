"""Figures for the write-up, from the recorded corner pictures (data/*.pkl). Ground truth is used only for plotting."""
import pickle, sys, numpy as np, importlib.util, matplotlib
from pathlib import Path
matplotlib.use("Agg"); import matplotlib.pyplot as plt
D=Path(__file__).resolve().parents[1]; sp=importlib.util.spec_from_file_location("fp",D/"drafts/find_particles_v2.py"); F=importlib.util.module_from_spec(sp); sp.loader.exec_module(F)
plt.rcParams.update({"font.size":12,"axes.titlesize":12}); ext=[-3.25,3.25,-3.25,3.25]
B=pickle.load(open(D/"data/dbg.pkl","rb"))
def model(p,off):
    hx,hy=(np.clip(1-np.abs((F.G[:,None]-o)/F.NODE_MAP-F.KV[None]),0,1) for o in off)
    return (F.HAT@F.node_values(p[None])[0]@F.HAT.T)*(hy@F.node_values((p+off)[None],F.NODE_MAP,12.4)[0]@hx.T)
(q0,t0),(q1,t1)=B[0],B[1]; _,e,_=F.map_place(q1,t1[None]); m=model(t1,e)
f,a=plt.subplots(1,4,figsize=(17,4.4),constrained_layout=True)
for A,I,n,lim in ((a[0],q0,"Picture with an old map mixed in",(0,1)),(a[1],q1,"Same place after a 0.02° tilt",(0,1)),(a[2],m,"Model at the true position",(0,1)),(a[3],q1-m,"Picture minus model",(-.1,.1))):
    im=A.imshow(I,origin="lower",extent=ext,cmap="gray" if lim[0]==0 else "RdBu_r",vmin=lim[0],vmax=lim[1]); A.set_title(n); A.set_xlabel("x from view centre (µm)"); f.colorbar(im,ax=A,shrink=.8)
a[0].set_ylabel("y from view centre (µm)"); f.savefig(D/"images/fresh_map_and_model.png",dpi=130)
W=[w for w in sum(pickle.load(open(D/"data/rec.pkl","rb")),[]) if w["fit"]<F.GOOD_FIT]; s=W[0]["s"]; seen=[]; off=np.arange(-300,301,6.); tot=0
for w in W:
    if w["s"]==s and not any(np.array_equal(w["q"],v["q"],equal_nan=True) for v in seen): seen.append(w)
n=min(4,len(seen)); f,a=plt.subplots(1,n,figsize=(4.3*n,4.4),constrained_layout=True,squeeze=False)
for i,w in enumerate(seen[:n]):
    X=F.square(w["t"],300,6.); _,e,_=F.map_place(w["q"],w["t"][None],w["off"]); tot=tot+F.corner_misfit(w["q"],X,e).reshape(len(off),-1)/1; A=a[0,i]; im=A.imshow(np.minimum(tot/(i+1),.3),origin="lower",extent=[-300,300,-300,300],cmap="viridis_r"); A.plot(0,0,"r+",ms=14,mew=2); A.set_title("after %d picture%s"%(i+1,"s" if i else "")); A.set_xlabel("x minus true x (nm)")
a[0,0].set_ylabel("y minus true y (nm)"); f.colorbar(im,ax=a[0,-1],shrink=.8,label="mean misfit (cut at 0.3)"); f.savefig(D/"images/position_narrows_down.png",dpi=130); print("start",s,"pictures",len(seen))
