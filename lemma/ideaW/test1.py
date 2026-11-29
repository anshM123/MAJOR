import numpy as np, time, json
from core import *
rng = np.random.default_rng(12345)
out = {}
for k, N in ((2,200),(3,100),(4,30)):
    t=time.time(); ok=0; worst=-np.inf; Ds=[]; rmin=np.inf
    for s in range(N):
        F,A = rand_FA(k,rng)
        D,r0,ri,eigs = D_val(F,A,k,return_all=True)
        Ds.append(D); rmin=min(rmin,r0)
        ok += D <= 1e-9
        worst=max(worst,D)
    out[k]=dict(N=N, frac=ok/N, worstD=worst, medianD=float(np.median(Ds)), min_r=rmin)
    print(k, out[k], f'{time.time()-t:.1f}s', flush=True)
json.dump(out, open('test1_results.json','w'), indent=1)
