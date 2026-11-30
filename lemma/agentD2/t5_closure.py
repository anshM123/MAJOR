"""T5: the admissible hull.  S is admissible iff tau_m(S,S,S) subset S, where
  tau_m(s,a,b) = sum_{L proper nonempty} (-1/2)^{|L|} {s,a,b}_L,   {s,a,b}_L = unmat_L( S_L A_L^* B_L )
(S_L = matricisation of s with the copies in L as rows).  Check the equivalence, then compute the closure
(smallest tau-closed subspace containing a given plane) for random and structured planes.
NOTE: the closure of tau-closed spaces under intersection is not assumed; 'hull' below = iterated span."""
import numpy as np, itertools, sys
from d2lib import *

rng = np.random.default_rng(5)

def mat(v, L, m):
    Lc = [i for i in range(m) if i not in L]
    T = v.reshape((3,) * m)
    return np.transpose(T, list(L) + Lc).reshape(3 ** len(L), -1), Lc

def unmat(Mx, L, Lc, m):
    T = Mx.reshape([3] * len(L) + [3] * len(Lc))
    return np.transpose(T, np.argsort(list(L) + Lc)).reshape(-1)

def tau(s, a, b, m, t=0.5):
    out = 0
    for r in range(1, m):
        for L in itertools.combinations(range(m), r):
            Sm, Lc = mat(s, L, m); Am, _ = mat(a, L, m); Bm, _ = mat(b, L, m)
            out = out + (-t) ** r * unmat(Sm @ Am.conj().T @ Bm, L, Lc, m)
    return out

def tau_defect(B, m, ntest=30):
    P = B @ B.conj().T; Pp = np.eye(P.shape[0]) - P
    k = B.shape[1]; worst = 0
    for _ in range(ntest):
        s, a, b = [B @ rand_c(k, rng) for _ in range(3)]
        v = tau(s, a, b, m)
        worst = max(worst, np.linalg.norm(Pp @ v) / (np.linalg.norm(s) * np.linalg.norm(a) * np.linalg.norm(b)))
    return worst

def hull(B, m, maxdim=None, tol=1e-9):
    B = orth(B)
    while True:
        k = B.shape[1]
        new = [B]
        idx = range(k)
        vecs = []
        if k ** 3 <= 400:
            for i in idx:
                for j in idx:
                    for l in idx:
                        vecs.append(tau(B[:, i], B[:, j], B[:, l], m))
        else:   # random triples span the same image of the trilinear map with high probability
            for _ in range(min(3 * B.shape[0], 400)):
                vecs.append(tau(B @ rand_c(k, rng), B @ rand_c(k, rng), B @ rand_c(k, rng), m))
        M = np.concatenate([B, np.array(vecs).T], axis=1)
        u, s, vh = np.linalg.svd(M, full_matrices=False)
        r = int(np.sum(s > tol * s[0]))
        B2 = u[:, :r]
        if r == k:
            return B2
        B = B2
        if maxdim and r >= maxdim:
            return B2

if __name__ == '__main__':
    # 1. equivalence check: tau-defect vs admissibility functional
    e = np.eye(3)
    for m in [2, 3]:
        dims = (3,) * m
        tests = {'random plane': orth(rand_c((3 ** m, 2), rng)),
                 'GHZ3': np.array([kron_all([e[j]] * m) for j in range(3)]).T.astype(complex)}
        for name, B in tests.items():
            print('m=%d %-14s admissibility %.2e  tau-defect %.2e' % (m, name, admissibility(B, dims), tau_defect(B, m)))
    try:
        B = np.load('adm_m3_k2_s1_0_pol.npy')
        print('m=3 found plane: admissibility %.2e  tau-defect %.2e' % (admissibility(B, (3,) * 3), tau_defect(B, 3)))
    except FileNotFoundError:
        pass
    # 2. hulls
    for m in [int(a) for a in sys.argv[1:]] or [2, 3]:
        for trial in range(2):
            Bh = hull(rand_c((3 ** m, 2), rng), m)
            print('m=%d random plane: hull dim %d of %d' % (m, Bh.shape[1], 3 ** m))
        # two generic product vectors
        Bp = np.array([kron_all([rand_c(3, rng) for _ in range(m)]) for _ in range(2)]).T
        print('m=%d plane spanned by two generic product vectors: hull dim %d' % (m, hull(Bp, m).shape[1]))
        Bp = np.array([kron_all([u] * m) for u in [rand_c(3, rng), rand_c(3, rng)]]).T
        print('m=%d span{u^m, v^m}: hull dim %d' % (m, hull(Bp, m).shape[1]))
        Bp = np.array([kron_all([e[0]] * m), kron_all([(e[0] + 0.5 * e[1]) / np.sqrt(1.25)] * m)]).T.astype(complex)
        print('m=%d span{0^m, (0+.5*1)^m} (qubit support): hull dim %d' % (m, hull(Bp, m).shape[1]))
        # real random plane
        print('m=%d real random plane: hull dim %d' % (m, hull(rng.standard_normal((3 ** m, 2)).astype(complex), m).shape[1]))
