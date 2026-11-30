"""Geometric click truncation test on the pair example.
C = u v^dag, u = (x)_p (sqrt(1-e)|00> + sqrt(e)|11>), v = (x)_p (sqrt(e)|11> + sqrt(1-e)|22>), m pairs, n = 2m.
Minimise ||C' - C||^2 / ||C||^2 over rank-r C' subject to the M-slice (penalty continuation on sum_{|J|=M+1} t_J).
usage: python geo_pair.py m eps M r starts"""
import sys, time, math
import numpy as np, torch
from ctlib import *

def build(m, e):
    up = torch.zeros(9, dtype=CD); up[0] = math.sqrt(1 - e); up[4] = math.sqrt(e)    # |00>,|11>
    vp = torch.zeros(9, dtype=CD); vp[4] = math.sqrt(e); vp[8] = math.sqrt(1 - e)    # |11>,|22>
    return pair_state(m, up), pair_state(m, vp)

def pair_state(m, a):
    """(x)_p a on the 9-dim pair space, as tensor (1,3,...,3)."""
    T = torch.tensor([1.0 + 0j], dtype=CD)
    for _k in range(m):
        T = torch.kron(T, a)
    return T.reshape([1] + [3] * (2 * m))

def tail(m, e, M):
    p2 = e * e / 9; p1 = 4 * e * e / 9; p0 = 1 - p1 - p2
    law = np.array([1.0])
    for _ in range(m):
        law = np.convolve(law, [p0, p1, p2])
    return law[M + 1:].sum(), law

def span_bound(m, e, M):
    q = sum(math.comb(m, k) * e ** k * (1 - e) ** (m - k) for k in range(M + 1))
    return 1 - ((1 + q) / 2) ** 2

if __name__ == "__main__":
    m = int(sys.argv[1]); e = float(sys.argv[2]); M = int(sys.argv[3]); r = int(sys.argv[4]); starts = int(sys.argv[5])
    n = 2 * m
    torch.set_num_threads(1)
    U, V = build(m, e)
    N0 = norm2(U, V).item()
    Js = subsets_k(n, M + 1)
    tl, law = tail(m, e, M)
    print("m=%d n=%d eps=%.3f M=%d r=%d  E K=%.3f  P(K>M)=%.4f  span-rank1 bound=%.4f" %
          (m, n, e, M, r, (2 / 3) * m * e * e, tl, span_bound(m, e, M)), flush=True)
    rng = np.random.default_rng(7 + 13 * m + M + 100 * r)
    best = None
    for st in range(starts):
        t0 = time.time()
        sc = 0.05 if st == 0 else 0.5
        X0 = torch.cat([U] + [torch.zeros_like(U)] * (r - 1)) + sc * torch.tensor(rng.standard_normal((r,) + tuple(U.shape[1:])) + 1j * rng.standard_normal((r,) + tuple(U.shape[1:])), dtype=CD) / math.sqrt(3 ** n)
        Y0 = torch.cat([V] + [torch.zeros_like(V)] * (r - 1)) + sc * torch.tensor(rng.standard_normal((r,) + tuple(V.shape[1:])) + 1j * rng.standard_normal((r,) + tuple(V.shape[1:])), dtype=CD) / math.sqrt(3 ** n)
        zx = torch.view_as_real(X0).clone().requires_grad_(True)
        zy = torch.view_as_real(Y0).clone().requires_grad_(True)
        for mu in [1.0, 10.0, 1e2, 1e3, 1e4, 1e5]:
            opt = torch.optim.LBFGS([zx, zy], lr=1, max_iter=3000, tolerance_grad=1e-12, tolerance_change=1e-15,
                                    history_size=50, line_search_fn='strong_wolfe')
            def closure():
                opt.zero_grad()
                X = to_c(zx); Y = to_c(zy)
                dist = (norm2(X, Y) - 2 * torch.real(inner(U, V, X, Y)) + N0) / N0
                pen = sum(tJ(X, Y, J, n) for J in Js) / N0
                f = dist + mu * pen
                f.backward()
                return f
            opt.step(closure)
        with torch.no_grad():
            X = to_c(zx); Y = to_c(zy)
            dist = ((norm2(X, Y) - 2 * torch.real(inner(U, V, X, Y)) + N0) / N0).item()
            nn = norm2(X, Y).item()
            viol = (sum(tJ(X, Y, J, n) for J in Js) / nn).item()
        print("  start %d: dist^2=%.5f  viol(rel)=%.2e  ||C'||^2/||C||^2=%.4f  dist^2/P(K>M)=%.3f  t=%.0fs" %
              (st, dist, viol, nn / N0, dist / tl, time.time() - t0), flush=True)
        if best is None or dist < best:
            best = dist
    print("BEST m=%d eps=%.3f M=%d r=%d dist^2=%.5f P(K>M)=%.4f ratio=%.3f" % (m, e, M, r, best, tl, best / tl), flush=True)
