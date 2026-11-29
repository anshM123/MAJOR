"""Roots t of det K_{B,t} (partial-trace system of Phi_t(C)P_B = 0) for random / given planes B.
K(t) = sum_k t^k M_k (degree n); solve the polynomial eigenproblem by companion linearisation.
usage: python3 ptrace_roots.py n seed trials [real]
"""
import sys
import numpy as np
import scipy.linalg as sl
from ptrace_system import build_system

d = 3


def coeff_mats(PB, n):
    # K(t) is a polynomial of degree n in t; recover coefficients by interpolation
    ts = np.arange(n + 1) * 0.5 + 0.1
    Ms = [build_system(PB, n, t)[0] for t in ts]
    V = np.vander(ts, n + 1, increasing=True)
    Vi = np.linalg.inv(V)
    coefs = [sum(Vi[k, j] * Ms[j] for j in range(n + 1)) for k in range(n + 1)]
    return coefs


def roots(PB, n):
    cs = coeff_mats(PB, n)
    m = cs[0].shape[0]
    # companion: K(t) v = 0, K = c0 + t c1 + ... + t^n cn
    if n == 1:
        w = sl.eigvals(cs[0], -cs[1])
        return w
    Z = np.zeros((m * n, m * n), dtype=complex)
    Wm = np.zeros((m * n, m * n), dtype=complex)
    for k in range(n - 1):
        Z[k * m:(k + 1) * m, (k + 1) * m:(k + 2) * m] = np.eye(m)
        Wm[k * m:(k + 1) * m, k * m:(k + 1) * m] = np.eye(m)
    for k in range(n):
        Z[(n - 1) * m:, k * m:(k + 1) * m] = -cs[k]
    Wm[(n - 1) * m:, (n - 1) * m:] = cs[n]
    w = sl.eigvals(Z, Wm)
    return w


if __name__ == '__main__':
    n = int(sys.argv[1]); seed = int(sys.argv[2]); trials = int(sys.argv[3])
    real = len(sys.argv) > 4
    rng = np.random.default_rng(seed)
    N = d ** n
    for tr in range(trials):
        B = rng.standard_normal((N, 2)) + (0 if real else 1j) * rng.standard_normal((N, 2))
        V, _ = np.linalg.qr(B)
        PB = V @ V.conj().T
        w = roots(PB, n)
        w = w[np.isfinite(w)]
        w = w[np.abs(w) < 1e6]
        rr = np.sort(w[np.abs(w.imag) < 1e-8].real)
        print(f"trial {tr}: #finite={len(w)} real roots:", np.round(rr, 6))
        cplx = w[np.abs(w.imag) >= 1e-8]
        print("    complex (re in [.3,.6]):", np.round(cplx[(cplx.real > .3) & (cplx.real < .6)], 4))
