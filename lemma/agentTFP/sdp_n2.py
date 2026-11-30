import numpy as np, cvxpy as cp, itertools, sys
from sdp import build
n=int(sys.argv[1]) if len(sys.argv)>1 else 2
G,cons,obj,subs=build(n,1.0,True,True)
pr=cp.Problem(cp.Maximize(obj),cons); pr.solve(solver='CLARABEL'); print('relaxation',pr.value)
for K in subs:
    ev=np.linalg.eigvalsh(G[K].value); print(K, 'eig',np.round(ev,4)); print(np.round(G[K].value,4))
# add rank-1 heuristic for full set: Gam_[n] = c c^T  -> relax via trace of Gam_[n] <= ... test: force Gam_[n]=0
cons2=cons+[G[tuple(range(n))]==0]
pr=cp.Problem(cp.Maximize(obj),cons2); pr.solve(solver='CLARABEL'); print('with Gam_full=0',pr.value)
