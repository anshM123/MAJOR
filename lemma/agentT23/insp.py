import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from lib import *
n = 3; d = int(sys.argv[2]) if len(sys.argv) > 2 else 2
p = np.load(sys.argv[1]); U, V = frame_np_from(p, n, d)
g = sectors_np(U, V, n, d); BK, DD = budgets_np(U, V, n, d)
DU = Dcomp_np(U[0], U[1], n, d); DV = Dcomp_np(V[0], V[1], n, d)
print('g:', {S: round(v, 5) for S, v in g.items()})
print('DU^2:', {K: round(v, 5) for K, v in DU.items()}); print('DV^2:', {K: round(v, 5) for K, v in DV.items()})
print('BK:', {K: round(v, 5) for K, v in BK.items()}, 'DD', DD)
for t in [2/3, 0.75, 0.8, 0.866, 1]:
    lhs = sum(t ** (len(S) - 1) * g[S] for S in g); print(f't={t:.3f} sum {lhs:+.5f}  +2site {lhs + 2*sum(BK[(j,)] for j in range(3)):+.5f}')
# Schmidt structure of u's
for nm, X in [('U', U), ('V', V)]:
    for k in range(2):
        x = X[k].reshape(d, d*d); s = np.linalg.svd(x, compute_uv=False)
        print(nm, k, 'svals A|BC', np.round(s, 4), ' B|AC', np.round(np.linalg.svd(X[k].reshape(d,d,d).transpose(1,0,2).reshape(d,d*d), compute_uv=False), 4),
              ' C|AB', np.round(np.linalg.svd(X[k].reshape(d*d, d).T, compute_uv=False), 4))
