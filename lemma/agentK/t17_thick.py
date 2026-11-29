"""thick lambda_+ : min over real skew J on (R^3)^n (x) R^3 of form with open weights (-1/2, lam, 1), lam slightly below thin g*(n)."""
import numpy as np, sys
sys.path.insert(0,'../agentJ')
import qlib
n=int(sys.argv[1]); lam=float(sys.argv[2]); st=int(sys.argv[3])
rng=np.random.default_rng(100+n)
dims=(3,)*(n+1)
best=qlib.minimize_form(dims,{n:(-0.5,lam,1.0)},rng,starts=st,iters=6000)
print(n,lam,'min ratio',best[0],flush=True)
