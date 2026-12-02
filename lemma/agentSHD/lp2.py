"""LP relaxation with the purification Psi on [n] (qubits) + L (qubit): split enumerator a_{k,e}.
constraints: a>=0; pure-state purity symmetry G_{r,eps} = G_{n-r,1-eps}; split shadow s_{j,tau}>=0; a_{00}=1.
objective sum_j c(j) s_{j, j mod 2}."""
import sys; sys.path.insert(0, '/home/user/MAJOR/lemma/agentSHD')
import numpy as np
from math import comb
from scipy.optimize import linprog
from shd import c_T1, c_T2
def K3(n, k, j):
    return sum(comb(k, i) * (-1) ** i * comb(n - k, j - i) * 3 ** (n - k - j + i) for i in range(0, min(k, j) + 1) if 0 <= j - i <= n - k)
def maps(n):
    N = n + 1; idx = [(k, e) for k in range(n + 1) for e in (0, 1)]; m = len(idx)
    G = {}; S = {}
    for r in range(n + 1):
        for eps in (0, 1):
            G[r, eps] = np.array([comb(n - k, r - k) * (e <= eps) * 2.0 ** (-r - eps) if r >= k else 0 for (k, e) in idx])
    for j in range(n + 1):
        for tau in (0, 1):
            S[j, tau] = np.array([4.0 ** -N * K3(n, k, j) * ((-1) ** tau if e else 3 ** (1 - tau)) for (k, e) in idx])
    return idx, G, S
def run(n, which, t=2/3, extra=()):
    idx, G, S = maps(n); m = len(idx)
    c = [c_T1(k, t) if which == 'T1' else c_T2(k, t) for k in range(n + 1)]
    obj = sum(c[j] * S[j, j % 2] for j in range(n + 1))
    A_eq = [np.eye(m)[idx.index((0, 0))]]; b_eq = [1]
    for r in range(n + 1):
        for eps in (0, 1):
            A_eq.append(G[r, eps] - G[n - r, 1 - eps]); b_eq.append(0)
    A_ub = [-S[j, tau] for j in range(n + 1) for tau in (0, 1)]; b_ub = [0] * len(A_ub)
    for row, b in extra: A_ub.append(row); b_ub.append(b)
    res = linprog(obj, A_ub=np.array(A_ub), b_ub=b_ub, A_eq=np.array(A_eq), b_eq=b_eq, bounds=[(0, None)] * m)
    return res, idx
if __name__ == '__main__':
    for which in ['T1', 'T2']:
        out = []
        for n in range(3, 16):
            r, idx = run(n, which)
            out.append(f'{r.fun:+.3e}' if r.status == 0 else r.message[:20])
        print(which, ' '.join(out))
    r, idx = run(3, 'T2'); print('n=3 T2 optimum a:', dict(zip(idx, r.x.round(4))))
