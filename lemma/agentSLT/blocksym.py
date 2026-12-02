"""Block-symmetric qubit states: chi = sum_{k} c_k |D^{n_1}_{k_1}> ... |D^{n_B}_{k_B}>  (k_b <= K_b).
Computes s_0(chi) = 2^-m sum_R Tr rho_R^2 (R enters only via counts r_b), the single-site spectra (lambda_max per block),
and the cross data with phi = |0^m> :  E(1+t)^w.
"""
import numpy as np, itertools
from scipy.special import gammaln

def lC(a, b):
    return gammaln(a + 1) - gammaln(b + 1) - gammaln(a - b + 1)

def split_coef(n, r, k, j):
    """amplitude of D^r_j (x) D^{n-r}_{k-j} in D^n_k"""
    if j < 0 or j > r or k - j < 0 or k - j > n - r: return 0.0
    return np.exp(0.5 * (lC(r, j) + lC(n - r, k - j) - lC(n, k)))

def reduced(c, ns, rs):
    """c: array shape (K_1+1,...,K_B+1); returns matrix M[(j_b),(l_b)] with rho_R = M M^dag (in Dicke bases of R and R^c)."""
    Ks = c.shape
    rows = list(itertools.product(*[range(min(K, r) + 1) for K, r in zip(Ks, rs)]))
    cols = list(itertools.product(*[range(min(K, n - r) + 1) for K, n, r in zip(Ks, ns, rs)]))
    M = np.zeros((len(rows), len(cols)), dtype=complex)
    for a, js in enumerate(rows):
        for b, ls in enumerate(cols):
            ks = tuple(j + l for j, l in zip(js, ls))
            if any(k >= K for k, K in zip(ks, Ks)): continue
            if any(k > n for k, n in zip(ks, ns)): continue
            v = c[ks]
            if v == 0: continue
            for n, r, k, j in zip(ns, rs, ks, js): v = v * split_coef(n, r, k, j)
            M[a, b] = v
    return M

def s0(c, ns):
    m = sum(ns); tot = 0.0
    for rs in itertools.product(*[range(n + 1) for n in ns]):
        M = reduced(c, ns, rs); G = M.conj().T @ M
        w = np.exp(sum(lC(n, r) for n, r in zip(ns, rs)) - m * np.log(2))
        tot += w * np.sum(np.abs(G) ** 2)
    return tot

def site_lmax(c, ns):
    out = []
    for b in range(len(ns)):
        rs = [0] * len(ns); rs[b] = 1
        M = reduced(c, ns, rs); rho = M @ M.conj().T
        out.append(np.linalg.eigvalsh(rho)[-1])
    return np.array(out)

def A_of(c, ns):
    return float(np.dot(ns, 1 - site_lmax(c, ns)))

def Ew(c, ns, t):
    """E(1+t)^w for phi = |0^m> (w = Hamming weight)"""
    tot = 0.0
    for ks in itertools.product(*[range(K) for K in c.shape]):
        if any(k > n for k, n in zip(ks, ns)): continue
        tot += abs(c[ks]) ** 2 * (1 + t) ** sum(ks)
    return tot

def normalise(c, ns):
    c = c.copy()
    for ks in itertools.product(*[range(K) for K in c.shape]):
        if any(k > n for k, n in zip(ks, ns)): c[ks] = 0
    return c / np.linalg.norm(c)

if __name__ == '__main__':
    # checks: W_m, and the m=6 maximiser a|1>|0^5> + b|0>|D^5_2>
    for m in [3, 8, 20]:
        c = np.zeros((2,)); c[1] = 1
        print('W', m, s0(c, [m]), (m + 1) / (2 * m), A_of(c, [m]))
    c = np.zeros((2, 3), dtype=complex); c[1, 0] = np.sqrt(0.2856); c[0, 2] = np.sqrt(1 - 0.2856)
    sv, A = s0(c, [1, 5]), A_of(c, [1, 5]); print('m6 maximiser s0', sv, 'A', A, '-log2 s/A', -np.log2(sv) / A)
