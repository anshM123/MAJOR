"""Is the biquadratic form f^pm_n(u,v) = v^T P_n^pm(u u^T) v a sum of squares of
bilinear forms (equivalently: is P_n^pm decomposable on real symmetric inputs)?
Maximise t such that f - t |u|^2 |v|^2 is SOS.
usage: python sos_test.py n sign [dims...]   (dims: restrict site i to R^{dims[i]})
"""
import sys
import numpy as np
import cvxpy as cp
from lib import Pmap, d

n = int(sys.argv[1]); sign = int(sys.argv[2])
dims = [int(x) for x in sys.argv[3:]] if len(sys.argv) > 3 else [3] * n
rng = np.random.default_rng(int(sys.argv[-1]) if False else 0)
# isometry Q: tensor product of coordinate embeddings R^{dims[i]} -> R^3
Q = np.ones((1, 1))
for di in dims:
    Qi = np.eye(3)[:, :di]
    Q = np.kron(Q, Qi)
N = 3 ** n; m = Q.shape[1]
# T[a,b,c,d] restricted
T = np.zeros((m, m, m, m))
for a in range(m):
    for c in range(m):
        Y = np.outer(Q[:, a], Q[:, c])
        Z = Q.T @ Pmap(Y, n, sign) @ Q
        T[a, :, c, :] = Z
# symmetrise: a<->c and b<->d
def sym(X):
    return (X + X.transpose(2, 1, 0, 3) + X.transpose(0, 3, 2, 1) + X.transpose(2, 3, 0, 1)) / 4
Ts = sym(T)
Id = np.einsum('ac,bd->abcd', np.eye(m), np.eye(m))
Ids = sym(Id)
G = cp.Variable((m * m, m * m), symmetric=True)
t = cp.Variable()
Gt = cp.reshape(G, (m * m * m * m,), order='C')
# build symmetrised G as linear expression: index maps
idx = np.arange(m ** 4).reshape(m, m, m, m)
perms = [idx, idx.transpose(2, 1, 0, 3), idx.transpose(0, 3, 2, 1), idx.transpose(2, 3, 0, 1)]
# only constrain unique representatives
cons = [G >> 0]
rows = []
seen = set()
reps = []
for a in range(m):
    for b in range(m):
        for c in range(a, m):
            for dd in range(m):
                if c == a and dd < b:
                    continue
                key = tuple(sorted([(a, b, c, dd), (c, b, a, dd), (a, dd, c, b), (c, dd, a, b)]))
                if key in seen:
                    continue
                seen.add(key)
                reps.append((a, b, c, dd))
import scipy.sparse as sp
Arows = []; rhs = []
for k, (a, b, c, dd) in enumerate(reps):
    cols = [perms[p][a, b, c, dd] for p in range(4)]
    Arows.append(cols)
    rhs.append((Ts[a, b, c, dd], Ids[a, b, c, dd]))
R = len(reps)
data = []; ri = []; ci = []
for k, cols in enumerate(Arows):
    for col in cols:
        ri.append(k); ci.append(col); data.append(0.25)
A = sp.csr_matrix((data, (ri, ci)), shape=(R, m ** 4))
tv = np.array([r[0] for r in rhs]); iv = np.array([r[1] for r in rhs])
cons.append(A @ Gt == tv - t * iv)
prob = cp.Problem(cp.Maximize(t), cons)
prob.solve(solver='CLARABEL')
print('n', n, 'sign', sign, 'dims', dims, 'status', prob.status, 'best t (SOS margin) =', t.value)
