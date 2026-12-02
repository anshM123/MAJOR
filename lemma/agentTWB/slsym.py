"""Spectator lemma, phi = |0^m> product, chi = sum_k c_k |D^m_k> (Dicke, k <= K): large-m search.
gap = 1 - sqrt(s'_0) - (1-t)/t * e,  e = sum_k |c_k|^2 ((1+t)^k - 1),  s'_0 = 2^-m sum_r C(m,r) Tr rho_r^2.
usage: slsym.py t K m1,m2,...
"""
import sys, numpy as np
from scipy.optimize import minimize
from scipy.special import gammaln
def lC(a, b): return gammaln(a + 1) - gammaln(b + 1) - gammaln(a - b + 1)
def s0(c, m):
    K = len(c) - 1; tot = 0.0
    for r in range(m + 1):
        A = np.zeros((K + 1, K + 1), dtype=complex)
        for k in range(K + 1):
            for j in range(0, min(k, r) + 1):
                l = k - j
                if l > m - r: continue
                A[j, l] = c[k] * np.exp(0.5 * (lC(r, j) + lC(m - r, l) - lC(m, k)))
        rho = A @ A.conj().T
        tot += np.exp(lC(m, r) - m * np.log(2)) * np.real(np.trace(rho @ rho))
    return tot
def gap(x, m, t, K):
    c = x[:K + 1] + 1j * x[K + 1:]; c = c / np.linalg.norm(c)
    e = sum(abs(c[k]) ** 2 * ((1 + t) ** k - 1) for k in range(K + 1))
    return 1 - np.sqrt(s0(c, m)) - (1 - t) / t * e
t = float(eval(sys.argv[1])); K = int(sys.argv[2])
rng = np.random.default_rng(0)
for m in [int(x) for x in sys.argv[3].split(',')]:
    best = (-9, None)
    for s in range(6):
        x0 = rng.standard_normal(2 * (K + 1))
        r = minimize(lambda x: -gap(x, m, t, K), x0, method='Nelder-Mead', options={'maxiter': 4000, 'xatol': 1e-9, 'fatol': 1e-12})
        r = minimize(lambda x: -gap(x, m, t, K), r.x, method='BFGS')
        if -r.fun > best[0]: best = (-r.fun, r.x)
    c = best[1][:K + 1] + 1j * best[1][K + 1:]; c = c / np.linalg.norm(c)
    print(f't={t:.4f} K={K} m={m}: max gap {best[0]:+.5f}  |c_k|^2 = {np.round(abs(c)**2, 3)}', flush=True)
