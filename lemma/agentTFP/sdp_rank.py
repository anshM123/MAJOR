# PPT relaxation + exact rank-one structure of the full-trace sector Gam_[n] = c c^T, c_kl = Tr(X_kl)/3^{n/2}
import numpy as np, cvxpy as cp, itertools, sys
from sdp import build
n=int(sys.argv[1]); rng=np.random.default_rng(0)
def val(c):
    G,cons,obj,subs=build(n,1.0,True,True)
    full=tuple(range(n)); cons=cons+[G[full]==np.outer(c,c)]
    pr=cp.Problem(cp.Maximize(obj),cons); pr.solve(solver='CLARABEL')
    return pr.value if pr.status=='optimal' else -np.inf
best=-np.inf
grid=[0,0.1,0.2,0.3,0.45]
for c11 in (grid if n==2 else [0]):
    for c12 in grid:
        for c21 in grid:
            c=np.array([c11,c12,c21,-c11])
            v=val(c); 
            if v>best: best=v; bc=c
print('n',n,'best over grid',best,bc)
