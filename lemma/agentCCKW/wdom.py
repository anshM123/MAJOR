"""OV-dominance test: for rho on L(2) x B(3), maximise over isometries W: C^3 -> (C^2)^k (x) C^m
   S(W) = sum_i C^2(rho'_{L B'_i}),  rho' = (I x W) rho (I x W)^dag.
By Osborne-Verstraete (+ monotonicity of the tangle roof), S(W) <= V(rho) for every W.
If max_W S(W) >= sum_pi C^2(rho^pi) then (*) holds for this rho.   usage: wdom.py k m ntrials seed"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, torch
from scipy.optimize import minimize
from tlib import conc, orth
from lib import lhs
torch.set_default_dtype(torch.float64)
k, m, N, seed = map(int, sys.argv[1:5]); rng = np.random.default_rng(seed); d = 3; Dp = 2**k*m
def S(rho, W):
    r = torch.einsum('xa,lamb,yb->lxmy', W, rho.reshape(2, d, 2, d), W.conj())
    n1 = k + 2; r = r.reshape((2,) + (2,)*k + (m,) + (2,) + (2,)*k + (m,))
    tot = 0
    for i in range(k):
        keep = [0, 1+i]; rest = [x for x in range(n1) if x not in keep]
        perm = keep + rest + [n1 + x for x in keep] + [n1 + x for x in rest]
        q = r.permute(perm).reshape(4, -1, 4, r.shape[0]*0 + int(np.prod([r.shape[x] for x in rest])))
        sub = torch.einsum('aibi->ab', q)
        tot = tot + conc(sub)**2
    return tot
def best_S(rho, starts=6):
    rt = torch.tensor(rho); best = 0
    def f(x):
        p = torch.tensor(x, requires_grad=True); W = orth(torch.complex(p[:Dp*d], p[Dp*d:]).reshape(Dp, d))
        v = -S(rt, W); v.backward(); return v.item(), np.nan_to_num(p.grad.numpy().copy())
    for s in range(starts):
        o = minimize(f, rng.standard_normal(2*Dp*d), jac=True, method='L-BFGS-B', options={'maxiter': 600}); best = max(best, -o.fun)
    return best
if __name__ == '__main__':
    worst = 9
    for t in range(N):
        if t == 0 and os.path.exists('pv_counter.npy'): rho = np.load('pv_counter.npy'); rk = 3
        else:
            rk = rng.integers(2, 7); G = rng.standard_normal((6, rk)) + 1j*rng.standard_normal((6, rk)); rho = G @ G.conj().T; rho /= np.trace(rho).real
        L = lhs(rho, d); s = best_S(rho); worst = min(worst, s - L)
        print(f'rank {rk}: sum_pi C^2 = {L:.5f}   max_W S >= {s:.5f}   margin {s-L:+.3e}', flush=True)
    print('min margin', worst)
