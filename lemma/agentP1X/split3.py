import sys; sys.path.insert(0,'.')
import numpy as np; from scipy.optimize import minimize
from star3b import lhs, unpack, mk, PAIRS
def parts(lam,r):
    Ss=np.array([np.sqrt(lam[k]*lam[l])*np.cross(r[k],r[l]) for k,l,n in PAIRS])
    Sk=np.array([np.sqrt(lam[k]*lam[l])*np.cross(r[n],r[3]) for k,l,n in PAIRS])
    tn=lambda M:np.linalg.svd(M,compute_uv=False).sum()
    return tn(Ss),tn(Sk)
tests={'split_sum':lambda lam,r:lhs(lam,r)-sum(parts(lam,r)),
       'split_sum_W2':lambda lam,r:lhs(lam,r,'W2')-sum(parts(lam,r))}
rng=np.random.default_rng(int(sys.argv[1]))
for nm in sys.argv[3:]:
    f=mk(tests[nm]); best=[]
    for s in range(int(sys.argv[2])):
        r=minimize(f,rng.standard_normal(27),method='L-BFGS-B',options={'maxiter':6000}); best.append(r.fun)
    print(nm,sorted(best)[:5],flush=True)
