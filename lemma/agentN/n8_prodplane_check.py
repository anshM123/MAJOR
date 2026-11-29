"""Direct check of Theorem N2 (common product-spanned plane) with complex random product vectors, d=3:
min generalised eigenvalue of (M - mu G, G) on L(V), V = span(f1,f2), f_j fully product.  Also the
nonnormal variant V != V' (both product-spanned): is M_k still true there (numerically)?"""
import numpy as np
from scipy.linalg import eigh
from nlib import Kmap, mu
rng = np.random.default_rng(11)
def prodvec(d, k, near=None, eps=1.0):
    v = np.array([1.0+0j])
    for i in range(k):
        a = rng.standard_normal(d) + 1j*rng.standard_normal(d)
        if near is not None: a = near[i] + eps*a
        v = np.kron(v, a/np.linalg.norm(a))
    return v
def minev(F, Gv, d, k, t):
    basis = [np.outer(F[:, j], Gv[:, l].conj()) for j in range(2) for l in range(2)]
    M = np.array([[np.vdot(Bm, Kmap(Bn, d, k, t)) for Bn in basis] for Bm in basis])
    G = np.array([[np.vdot(Bm, Bn) for Bn in basis] for Bm in basis])
    return eigh(M - mu(k, t)*G, G, eigvals_only=True)[0]
for (d, k) in [(3, 2), (3, 3), (3, 4), (2, 5)]:
    for t in (0.3, 0.45, 0.5):
        common = min(minev(np.stack([prodvec(d, k), prodvec(d, k)], 1), None or np.stack([prodvec(d, k), prodvec(d, k)], 1), d, k, t) for _ in range(1))
        cm, nn = np.inf, np.inf
        for _ in range(30):
            # structured: local vectors drawn from small sets to create overlaps near 0/1
            base = [np.eye(d)[rng.integers(d)] for i in range(k)]
            f1 = prodvec(d, k, base, rng.choice([0.01, 0.3, 2.0])); f2 = prodvec(d, k, base, rng.choice([0.01, 0.3, 2.0]))
            F = np.stack([f1, f2], 1)
            cm = min(cm, minev(F, F, d, k, t))
            g1 = prodvec(d, k, base, rng.choice([0.01, 0.3, 2.0])); g2 = prodvec(d, k, base, rng.choice([0.01, 0.3, 2.0]))
            nn = min(nn, minev(F, np.stack([g1, g2], 1), d, k, t))
        print(f"d={d} k={k} t={t}: common product plane min gen-ev = {cm:.3e};  V != V' product planes min = {nn:.3e}")
