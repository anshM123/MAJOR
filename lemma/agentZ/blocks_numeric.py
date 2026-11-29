"""Least eigenvalue of A_N on H_m(V), V = (R^3)^{(x)N}, built from the DEFINITION (vector fields x_p d_q on the
monomial basis of degree-m polynomials), floating point.

Harmonic restriction: A_N commutes with multiplication by |x|^2 (rotations kill |x|^2) and with K = |x|^2 Laplacian,
which is the Fischer-adjoint square Delta^* Delta, is >= 0, vanishes exactly on H_m and is >= 2(2m - 2 + n) > 0
on |x|^2 P_{m-2}.  So lambda_min(A_N | H_m) = lambda_min(A_N + t K) on P_m for t large; we check that the bottom
eigenvector is harmonic.  Fischer Gram G = diag(alpha!), and G A is symmetric (checked).

Compared with: the exact coherent value at the product null zero, m[(5/2)^N - 2^-N] (upper bound, Z.md Cor. 2),
the pair bound H(iv), and (N = 3, m = 2) the value 31 - 1 = 30 predicted by OBSTRUCTIONS.md line 426 (sector
(1,2,0) of M_3 has eigenvalue -1/2).
"""
import numpy as np, itertools, sys
import scipy.sparse as sp
from scipy.sparse.linalg import eigsh
from math import factorial, lgamma, exp

def monomials(n, m):
    out = []
    def rec(i, left, cur):
        if i == n - 1:
            out.append(tuple(cur + [left])); return
        for k in range(left, -1, -1):
            rec(i + 1, left - k, cur + [k])
    rec(0, m, [])
    return out

def build(N, m):
    n = 3 ** N
    mons = monomials(n, m)
    idx = {e: k for k, e in enumerate(mons)}
    D = len(mons)
    E = np.array(mons, dtype=np.int64)
    cache = {}
    def Epq(p, q):
        if (p, q) in cache: return cache[(p, q)]
        rows, cols, vals = [], [], []
        sel = np.nonzero(E[:, q] > 0)[0]
        for k in sel:
            e = list(mons[k]); c = e[q]; e[q] -= 1; e[p] += 1
            rows.append(idx[tuple(e)]); cols.append(k); vals.append(c)
        M = sp.csr_matrix((vals, (rows, cols)), shape=(D, D), dtype=float)
        cache[(p, q)] = M
        return M
    A = sp.csr_matrix((D, D))
    for k in range(N + 1):
        for S in itertools.combinations(range(N), k):
            Sc = [s for s in range(N) if s not in S]
            if not Sc: continue
            r = 3 ** len(Sc)
            C = sp.csr_matrix((D, D))
            for i in range(r):
                for j in range(i + 1, r):
                    di = np.unravel_index(i, [3] * len(Sc)); dj = np.unravel_index(j, [3] * len(Sc))
                    L = sp.csr_matrix((D, D))
                    for a in itertools.product(range(3), repeat=len(S)):
                        fi = [0] * N; fj = [0] * N
                        for t, s in enumerate(S): fi[s] = a[t]; fj[s] = a[t]
                        for t, s in enumerate(Sc): fi[s] = di[t]; fj[s] = dj[t]
                        I = np.ravel_multi_index(fi, [3] * N); J = np.ravel_multi_index(fj, [3] * N)
                        L = L + Epq(I, J) - Epq(J, I)
                    C = C - L @ L
            A = A + (-0.5) ** k * C
    # K = |x|^2 Laplacian on P_m
    rows, cols, vals = [], [], []
    for kk, e in enumerate(mons):
        for q in range(n):
            if e[q] >= 2:
                c = e[q] * (e[q] - 1)
                for p in range(n):
                    f = list(e); f[q] -= 2; f[p] += 2
                    rows.append(idx[tuple(f)]); cols.append(kk); vals.append(c)
    K = sp.csr_matrix((vals, (rows, cols)), shape=(D, D), dtype=float)
    g = np.array([np.prod([factorial(t) for t in e]) for e in mons], dtype=float)
    return A.tocsr(), K, g, mons

def lam_min_harm(N, m):
    A, K, g, mons = build(N, m)
    Gs = sp.diags(np.sqrt(g)); Gi = sp.diags(1 / np.sqrt(g))
    As = Gs @ A @ Gi; Ks = Gs @ K @ Gi
    asym = abs(As - As.T).max() if As.nnz else 0.0
    n = 3 ** N
    t = 50.0 * (3 ** N) * m / (2 * (2 * m - 2 + n))   # pushes non-harmonic blocks far up
    M = (As + t * Ks); M = (M + M.T) / 2
    D = M.shape[0]
    if D <= 2500:
        w, V = np.linalg.eigh(M.toarray())
        lam, vec = w[0], V[:, 0]
    else:
        w, V = eigsh(M, k=3, which='SA', tol=1e-10, maxiter=20000)
        o = np.argsort(w); lam, vec = w[o[0]], V[:, o[0]]
    harm_res = np.linalg.norm(Ks @ vec)
    return lam, asym, harm_res, D

def main():
    cases = [(2, m) for m in range(1, 7)] + [(3, m) for m in range(1, 5)]
    if len(sys.argv) > 1: cases = [tuple(map(int, c.split(','))) for c in sys.argv[1:]]
    for N, m in cases:
        lam, asym, hres, D = lam_min_harm(N, m)
        coh = m * (2.5 ** N - 0.5 ** N)
        pair = m / 2 ** N * ((26 - m) * 5 ** (N - 2) + m - 2)
        print(f"N={N} m={m} dim P_m={D}: lambda_min(A_N|H_m) = {lam:.10f}; asym(G A)={asym:.1e}; "
              f"|K v|={hres:.1e}; coherent upper m[(5/2)^N-2^-N] = {coh:.4f}; pair lower H(iv) = {pair:.4f}", flush=True)

if __name__ == "__main__":
    main()
