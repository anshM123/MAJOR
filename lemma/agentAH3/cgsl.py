"""CGSL_n (coordinator's reformulation) with the exact sector infimum g(P) = r2+r3+r4-r1.
P_S = (U(x)V)^dag L_S (U(x)V), U,V orthonormal 2-frames.  Statement: sum_S w_S g(P_S) >= -2 R(U,V),
R = DD (=1, CGSL) or a component budget (DK, Dc<c>, ...).
usage: python3 -I cgsl.py check            (g vs brute-force SL(2) minimisation)
       python3 -I cgsl.py <w> <R> <d> <starts> <seed>
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, torch
from scipy.optimize import minimize
from core import *
from adv import make_stat
from adv2 import Rfun
J = torch.tensor(np.kron([[0, -1j], [1j, 0]], [[0, -1j], [1j, 0]]))

def Pmats(U, V):
    """P_S[(k,l),(k',l')] = <u_k v_l | L_S | u_k' v_l'>"""
    n = U[0].ndim; out = {S: torch.zeros(4, 4, dtype=torch.complex128) for S in subsets(n) if S}
    rows = []
    for k in range(2):
        for l in range(2):
            row = []
            for kp in range(2):
                for lp in range(2):
                    F = all_f(U[k], V[l], U[kp], V[lp])
                    row.append(sectors_from_f(F, n))
            rows.append(row)
    for S in out:
        out[S] = torch.stack([torch.stack([rows[i][j][S] for j in range(4)]) for i in range(4)])
    return out

def g(P):
    P = (P + P.conj().T) / 2
    w, Q = torch.linalg.eigh(P)
    sq = Q @ torch.diag(torch.sqrt(torch.clamp(w, min=0)).to(P.dtype)) @ Q.conj().T
    R = sq @ J @ P.conj() @ J @ sq
    ev = torch.linalg.eigvalsh((R + R.conj().T) / 2)
    r = torch.sqrt(torch.clamp(ev, min=1e-30)).flip(0)
    return r[1] + r[2] + r[3] - r[0]

def orth(a, b):
    a = a / torch.linalg.norm(a); b = b - torch.vdot(a, b) * a; b = b / torch.linalg.norm(b)
    return a, b

def frame(p, n, d):
    D = d**n; z = torch.complex(p[:4*D], p[4*D:]).reshape(4, D)
    u0, u1 = orth(z[0], z[1]); v0, v1 = orth(z[2], z[3]); sh = (d,)*n
    return [u0.reshape(sh), u1.reshape(sh)], [v0.reshape(sh), v1.reshape(sh)]

def value(p, n, d, w, tau, Rname):
    U, V = frame(p, n, d); P = Pmats(U, V)
    lhs = sum(w[S] * g(P[S]) for S in w if w[S] != 0)
    return (-lhs / 2 - tau * Rfun(Rname, U[0], U[1], V[0], V[1], tau))   # valid iff <= 0 (DD = 1)

def check():
    rng = np.random.default_rng(5); n, d = 3, 2; worst = 0
    for _ in range(6):
        p = torch.tensor(rng.standard_normal(8*d**n)); U, V = frame(p, n, d); P = Pmats(U, V)
        for S in [(0,), (0, 1), (0, 1, 2)]:
            best = 1e9
            for _ in range(8):
                def f(q):
                    A = q[:4] + 1j*q[4:]; M = A.reshape(2, 2); M = M / np.sqrt(np.linalg.det(M) + 0j)
                    Xw = [M[0, 0]*U[0].numpy() + M[1, 0]*U[1].numpy(), M[0, 1]*U[0].numpy() + M[1, 1]*U[1].numpy()]
                    return ell_all(Xw, [V[0].numpy(), V[1].numpy()])[S]
                best = min(best, minimize(f, rng.standard_normal(8), method='Nelder-Mead', options={'maxiter': 4000, 'xatol': 1e-10, 'fatol': 1e-12}).fun)
            worst = max(worst, abs(best - g(P[S]).item()))
    print('max |brute-force inf_{det=1} ell_S - g(P_S)| =', worst)

if __name__ == '__main__':
    if sys.argv[1] == 'check': check(); sys.exit()
    wname, Rname, d, starts, seed = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
    n = int(os.environ.get('NSITES', '3'))
    w, tau = make_stat(wname, n); rng = np.random.default_rng(seed); best = -9
    for s in range(starts):
        def fg(x):
            p = torch.tensor(x, requires_grad=True); v = value(p, n, d, w, tau, Rname); (-v).backward()
            return -v.item(), np.nan_to_num(p.grad.numpy().copy())
        res = minimize(fg, rng.standard_normal(8*d**n), jac=True, method='L-BFGS-B', options={'maxiter': 2000})
        best = max(best, -res.fun)
        if -res.fun >= best: np.save(f'cgsl_{wname.replace("/","_")}_{Rname}_d{d}.npy', res.x)
    print(f'CGSL {wname} R={Rname} d={d} n={n}: max excess (valid iff <=0) {best:.3e}', flush=True)
