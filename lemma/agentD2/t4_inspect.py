import numpy as np, sys, itertools
from d2lib import *
from adm_search import W_matrix, make_f, local_marginal_ranks
from scipy.optimize import minimize
B = np.load(sys.argv[1]); m = int(sys.argv[2]); dims = (3,)*m; D = 3**m; k = B.shape[1]
print('admissibility', admissibility(B, dims))
# polish
W = W_matrix(dims); fg, unpack = make_f(W, D, k)
x = np.concatenate([B.real.reshape(-1), B.imag.reshape(-1)])
for it in range(3):
    res = minimize(fg, x, jac=True, method='BFGS', options={'maxiter': 3000, 'gtol': 1e-14})
    x = res.x
B = orth(unpack(x)); np.save(sys.argv[1].replace('.npy','_pol.npy'), B)
print('polished admissibility', admissibility(B, dims))
P = B @ B.conj().T
# marginal spectra of P/k
for s in range(m):
    T = P.reshape(list(dims)*2); others=[i for i in range(m) if i!=s]
    rho = np.einsum(T, list(range(2*m)), [s, m+s]) if False else None
from d2lib import ptrace
for s in range(m):
    J = [i for i in range(m) if i != s]
    print('copy', s, 'marginal spectrum of P/k:', np.round(np.linalg.eigvalsh(ptrace(P, dims, J)).real / k, 4))
# per-cut ternary closure
def mat(v, L):
    Lc = [i for i in range(m) if i not in L]
    T = v.reshape(dims); return np.transpose(T, list(L)+Lc).reshape(3**len(L), -1), Lc
def unmat(Mx, L, Lc):
    T = Mx.reshape([3]*len(L) + [3]*len(Lc)); inv = np.argsort(list(L)+Lc)
    return np.transpose(T, inv).reshape(-1)
rng = np.random.default_rng(0)
Pp = np.eye(D) - P
for r in range(1, m):
    for L in itertools.combinations(range(m), r):
        errs = []; errsJ = []
        for t in range(20):
            s, a, b = [B @ rand_c(k, rng) for _ in range(3)]
            Sm, Lc = mat(s, L); Am, _ = mat(a, L); Bm, _ = mat(b, L)
            v = unmat(Sm @ Am.conj().T @ Bm, L, Lc)
            vj = unmat(Sm @ Am.conj().T @ Bm + Bm @ Am.conj().T @ Sm, L, Lc)
            errs.append(np.linalg.norm(Pp @ v) / np.linalg.norm(v)); errsJ.append(np.linalg.norm(Pp @ vj) / np.linalg.norm(vj))
        print('cut', L, 'TRO defect %.2e   Jordan defect %.2e' % (max(errs), max(errsJ)))
# product vectors in S? minimise distance of a product vector to S
def pd(x):
    vs = [x[6*i:6*i+6].view(complex) for i in range(m)]
    v = kron_all(vs); v = v/np.linalg.norm(v)
    return np.linalg.norm(Pp @ v)**2
best = min(minimize(pd, rng.standard_normal(6*m)).fun for _ in range(30))
print('min dist^2 of a product vector to S:', best)
# Schmidt ranks of vectors in S across each single cut
for s in range(m):
    v = B @ rand_c(k, rng); Mx, _ = mat(v, (s,))
    print('cut', s, 'singular values of a generic vector:', np.round(np.linalg.svd(Mx, compute_uv=False), 4))
