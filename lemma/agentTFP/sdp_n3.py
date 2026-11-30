import numpy as np, cvxpy as cp, itertools, sys
from sdp import build
n=3
G,cons,obj,subs=build(n,1.0,True,True)
cons=cons+[G[(0,1,2)]==0]
pr=cp.Problem(cp.Maximize(obj),cons); pr.solve(solver='CLARABEL'); print('relaxation n=3, Gam_full=0:',pr.value)
for K in subs:
    print(K,'eig',np.round(np.linalg.eigvalsh(G[K].value),5)); print(np.round(G[K].value,5))
np.save('pm_n3.npy',{K:G[K].value for K in subs},allow_pickle=True)
