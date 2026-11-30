"""inf over v of lambda_min(T_v) at b=3, s=2/5 (hill climbing downward)."""
import numpy as np
from sd2 import lam, Wb
s=0.4; b=3; WR=Wb(s,b); rng=np.random.default_rng(9)
v0=np.zeros(27,complex)
for i in range(3):
    idx=[0,0,0]; idx[i]=1; v0[np.ravel_multi_index(idx,(3,3,3))]=1
for start in range(3):
    v=v0.copy() if start==0 else rng.normal(size=27)+1j*rng.normal(size=27)
    v/=np.linalg.norm(v); best=lam(v,s,b,WR)[0]; step=0.3
    for it in range(150):
        w=v+step*(rng.normal(size=27)+1j*rng.normal(size=27))/np.sqrt(54); w/=np.linalg.norm(w)
        lo,hi,_=lam(w,s,b,WR)
        if lo<best: v,best=w,lo
        else: step*=0.98
    print("b=3 s=0.4 start %d: min lambda_min = %.5f (lambda_max there %.6f)"%(start,best,lam(v,s,b,WR)[1]),flush=True)
