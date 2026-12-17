import pickle, numpy as np, sys
sys.path.insert(0,"runs/scratch")
from det import detect
from mlm3 import skills
O="runs/scratch/man/"; t=np.deg2rad(276.5); Q={}
for s in (1,2):
    D=pickle.load(open(O+"s%d.pkl"%s,"rb")); cx,cy=D["centre"]; P=D["P"]; T=np.array([[p["x_nm"],p["y_nm"]] for p in P])
    for d in (-8,-16):
        img=D["im"][d].reshape(2048,2,2048,2).mean((1,3)); px=D["px"]*2; R=detect(img,px,5,.5,1); u=(R[:,0]-1023.5)*px; v=-(R[:,1]-1023.5)*px
        X=np.c_[cx+u*np.cos(t)+v*np.sin(t),cy-u*np.sin(t)+v*np.cos(t)]; dm=np.hypot(*(X[:,None]-T[None]).transpose(2,0,1)); g=dm.min(1)<40; Q[s,d]=(R,X+np.median((T[dm.argmin(1)]-X)[g],0),(cx,cy))
REQ=[(lo,a) for lo in (10.,20.,40.) for a in ([1,1.6],[3,50])]
def f1(s,d,bc,bn,ra,rb):
    R,X,c=Q[s,d]; L,W,A=R[:,2],R[:,3],R[:,4]; l,w=np.maximum(L-bn,1),np.maximum(W-bn,1); r=l/w; e=np.where(L/W>1.7,(1.5*w*w*l)**(1/3),1.2407*np.maximum(np.sqrt(A)-bc,1)); inb=(abs(X-c)<3000).all(1); o=[]
    for lo,a in REQ:
        k=inb&(e>=lo)&(e<=3*lo)&((L/W<ra) if a[0]==1 else (r>=rb)); o.append(skills.check(None,"find_particles",{"size_nm":[lo,3*lo],"aspect":a},{"centre_nm":c},{"positions_nm":X[k].tolist()})[1]["f1"])
    return np.array(o)
for d in (-8,-16):
    best=max(((f1(1,d,bc,bn,ra,rb),bc,bn,ra,rb) for bc in (3,5,7,9) for bn in (0,2,4) for ra in (1.5,1.7) for rb in (2.6,2.9)),key=lambda z:z[0].min()+z[0].mean())
    print("defocus",d,"best size correction cube %g needle %g nm, aspect cuts %g %g"%best[1:]); print("   start 1 (tuned)  ",best[0].round(2)); print("   start 2 (unseen) ",f1(2,d,*best[1:]).round(2),flush=True)
