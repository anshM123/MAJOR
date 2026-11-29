"""g* for ONE site of dimension d with Werner form W_d = I - 1/2 |Omega><Omega| (in K for every d)."""
import numpy as np, klib, sys
rng=np.random.default_rng(3)
for d in [3,4,6,9,16,27]:
    # n=1 site of dim d
    lo,hi=2.0,8.0
    for it in range(12):
        mid=(lo+hi)/2
        v,_=klib.minimize_L(1,mid,rng,starts=4,d=d)
        if v<-1e-10: hi=mid
        else: lo=mid
    print(d, lo, hi, flush=True)
