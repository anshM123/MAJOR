"""Compare sum_pi C^2(rho^pi) with lower bounds of V: V2 = max over 2-outcome {ee^dag, I-ee^dag},
V3 = max over orthonormal bases (3 outcomes), V = full POVM (roof).   usage: vproj.py N seed"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, torch
from scipy.optimize import minimize
from lib import lhs, T
from roof import roof
from tlib import orth
torch.set_default_dtype(torch.float64); d = 3
def var_of(rho, Q):   # Q rows = POVM vectors (rank-1) or list of projectors
    R4 = rho.reshape(2, d, 2, d)
    M = torch.einsum('ka,lamb,kb->klm', Q, R4, Q.conj())
    p = torch.real(M[:, 0, 0] + M[:, 1, 1])
    s = torch.stack([2*torch.real(M[:, 0, 1]), -2*torch.imag(M[:, 0, 1]), torch.real(M[:, 0, 0] - M[:, 1, 1])], 1)
    a = s.sum(0)
    return torch.sum((s - p[:, None]*a[None, :])**2 / p[:, None])
def V3(rho, rng, starts=8):
    rt = torch.tensor(rho); best = 0
    def f(x):
        p = torch.tensor(x, requires_grad=True); Q = orth(torch.complex(p[:9], p[9:]).reshape(3, 3))
        v = -var_of(rt, Q); v.backward(); return v.item(), np.nan_to_num(p.grad.numpy().copy())
    for s in range(starts):
        o = minimize(f, rng.standard_normal(18), jac=True, method='L-BFGS-B'); best = max(best, -o.fun)
    return best
def V2(rho, rng, starts=8):
    rt = torch.tensor(rho); best = 0; R4 = rt.reshape(2, d, 2, d)
    def f(x):
        p = torch.tensor(x, requires_grad=True); e = torch.complex(p[:3], p[3:]); e = e/torch.sqrt(torch.sum(torch.abs(e)**2))
        M = torch.einsum('a,lamb,b->lm', e, R4, e.conj()); M2 = torch.einsum('lama->lm', R4) - M
        out = 0; a = None
        ss = []
        for X in (M, M2):
            ss.append((torch.real(X[0, 0] + X[1, 1]), torch.stack([2*torch.real(X[0, 1]), -2*torch.imag(X[0, 1]), torch.real(X[0, 0] - X[1, 1])])))
        (p1, s1), (p2, s2) = ss
        v = -torch.sum((p2*s1 - p1*s2)**2)/(p1*p2*(p1 + p2)); v.backward(); return v.item(), np.nan_to_num(p.grad.numpy().copy())
    for s in range(starts):
        o = minimize(f, rng.standard_normal(6), jac=True, method='L-BFGS-B'); best = max(best, -o.fun)
    return best
if __name__ == '__main__':
    N = int(sys.argv[1]); rng = np.random.default_rng(int(sys.argv[2]))
    for t in range(N):
        rk = rng.integers(1, 7); G = rng.standard_normal((6, rk)) + 1j*rng.standard_normal((6, rk)); rho = G @ G.conj().T; rho /= np.trace(rho).real
        L = lhs(rho, d); v2 = V2(rho, rng); v3 = V3(rho, rng); v = T(rho, d) - roof(rho, d, rng=rng)[0]
        print(f'rank {rk}: sumC2 {L:.5f}  V2 {v2:.5f}  V3 {v3:.5f}  V {v:.5f}', flush=True)
