"""threshold s at which W_b stops being an anchor (lambda_max > 1)."""
import numpy as np
from sd2 import lam, Wb
def wst(b):
    v=np.zeros(3**b,complex)
    for i in range(b):
        idx=[0]*b; idx[i]=1; v[np.ravel_multi_index(idx,(3,)*b)]=1
    return v
for b,ss in ((3,(0.46,0.47,0.48,0.49)),(4,(0.44,0.46,0.48))):
    for s in ss:
        lo,hi,_=lam(wst(b),s,b,Wb(s,b))
        print("W_%d s=%.2f spec T=[%.4f, %.4f] %s"%(b,s,lo,hi,"ANCHOR" if hi<1+1e-6 else "not anchor"),flush=True)
