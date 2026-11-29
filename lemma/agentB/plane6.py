# n-site plane test of the "odd pair" rule: r_A + r_B >= 0 for disjoint odd A,B; uses map form on R^2 sites
import numpy as np,sys
sys.path.insert(0,'.')
from plane import Fmat
from scipy.optimize import minimize as smin
rng=np.random.default_rng(1)
def val(x,ts,s):
    N=2**len(ts); u=x[:N]/np.linalg.norm(x[:N]); v=x[N:]/np.linalg.norm(x[N:])
    return v@Fmat(u,ts,s,2)@v
def run(ts,s=1,restarts=12):
    N=2**len(ts); best=np.inf
    for r in range(restarts):
        res=smin(val,rng.standard_normal(2*N),args=(ts,s),method='L-BFGS-B',options={'maxiter':3000})
        best=min(best,res.fun)
    return best
for ts in [[0.51]+[0.3]*5,[0.55]+[0.3]*5,[0.6]+[0.3]*5,[0.6]+[0.3]*3+[0.,0.]]:
    r=[1-2*t for t in ts]
    print(ts,'min',run(ts),' pred sign r1+prod(r2..r6)=',r[0]+np.prod(r[1:]),flush=True)
