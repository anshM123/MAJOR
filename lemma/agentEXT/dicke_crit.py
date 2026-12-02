"""Dicke-pair frames (D_k, D_l), 1 <= k < l <= n-1: critical points of r by symmetric criticality (PROOF.md §2),
outside class P (span has no product vector) and without spectator.  Values r(D_k, D_l) vs the GHZ values, gradient
check, and (for small n) the Morse index.   usage: dicke_crit.py nmax hessian_nmax"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ext import *
nmax, hmax = int(sys.argv[1]), int(sys.argv[2])
def dicke(n, k):
    v = np.zeros(2 ** n, complex)
    for S in itertools.combinations(range(n), k): v[sum(1 << (n - 1 - j) for j in S)] = 1
    return v / np.linalg.norm(v)
for n in range(3, nmax + 1):
    D = 2 ** n; om = om_c1(n)
    def rf(x):
        S, S2, Q = SSQ_fast(frame_from(x, D), n, 2, om); return -Q / torch.sqrt(S * S2)
    gh = max(r_ghz(m, n) for m in range(2, n + 1))
    print(f'n={n}: max_m r_GHZ(m) = {gh:.6f}', flush=True)
    for k in range(1, n):
        for l in range(k + 1, n):
            U = np.stack([dicke(n, k), dicke(n, l)])
            x = torch.tensor(np.concatenate([U.T.real.reshape(-1), U.T.imag.reshape(-1)]), requires_grad=True)
            v = rf(x); g, = torch.autograd.grad(v, x)
            s = f'  (D{k},D{l}): r = {v.item():+.8f}  |grad| = {g.norm().item():.1e}'
            if n <= hmax and v.item() > 0:
                H = torch.autograd.functional.hessian(rf, x.detach()).numpy(); w = np.linalg.eigvalsh((H + H.T) / 2)
                sc = 1e-7 * max(1, abs(w).max())
                s += f'  index(asc/0/desc) = {(w > sc).sum()}/{(abs(w) <= sc).sum()}/{(w < -sc).sum()}  top ascent eig = {w.max():.4f}'
            print(s, flush=True)
