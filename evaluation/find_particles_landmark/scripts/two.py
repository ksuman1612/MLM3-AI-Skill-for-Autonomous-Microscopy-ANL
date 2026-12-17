import sys,pickle; sys.path.insert(0,"runs/scratch")
from loc2 import *
from scipy.optimize import least_squares
cc=1047.1
def two(g,p,D):
    n0=np.floor(D/cc)*cc; r1=np.clip((n0+cc-g)/cc,0,1); w=(g>n0-1500)&(g<n0+1500)
    f=lambda v:v[2]*r1*np.clip(.5+(v[0]-g)/v[1],0,1)-p
    b=min((least_squares(lambda v:f(v)[w],[z,1000.,1.],x_scale=[100,100,.1]) for z in (D-600,D,D+600)),key=lambda r:r.cost); return b.x,np.sqrt(2*b.cost/w.sum()),np.sqrt(np.mean((r1-p)[w]**2))
if __name__=="__main__":
    for true,g,p,b,px in pickle.load(open(O+"prof.pkl","rb")):
        v,s,s1=two(g,p,true); print("true edge %5.0f | second ramp middle %5.0f width %5.0f | middle minus true edge %6.1f | fit error %.4f (one ramp: %.4f)"%(true,v[0],v[1],v[0]-true,s,s1))
