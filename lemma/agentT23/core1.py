"""One-site core (x) spectator class: u_k = a_k (x) phi, v_k = b_k (x) chi, spectator on m sites (dim d each).
Exact: sum_{S!=0} t^{|S|-1} g_S = 2 e/t + g_A (1+e),  e = <phi chi| (x)(1+tL) - 1 |phi chi>,  g_A >= -2 (=-2 at d=2).
Sitewise budget (n=m+1): D^A_U D^A_V = sqrt(sig_phi sig_chi), sig = <phi phi| (x) P^s |phi phi>; plus components K={A}+J, |J| even>=2
Statement with budget coefficients b_k on |K|=k (k odd):  (1-t) e/t >= 1 - sum_K b_|K| D^K D^K   (worst case g_A=-2)
usage: python3 -I core1.py m d t b3 [b5] nstarts
"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, torch
from scipy.optimize import minimize
from lib import ops, subsets, CT, tkron
m, d, t, b3 = int(sys.argv[1]), int(sys.argv[2]), float(eval(sys.argv[3])), float(sys.argv[4]); ns = int(sys.argv[5])
O = ops(m, d); D = d ** m
E = sum(t ** len(R) * O['L'][R] for R in subsets(m) if R)
Et = torch.tensor(E).to(CT); Pit = {T: O['Pit'][T].to(CT) for T in subsets(m) if len(T) % 2 == 0}
def val(p):
    z = torch.complex(p[:2*D], p[2*D:]).reshape(2, D)
    phi = z[0] / torch.linalg.norm(z[0]); chi = z[1] / torch.linalg.norm(z[1])
    w = tkron(phi, chi); e = torch.real(w.conj() @ Et @ w)
    pp = tkron(phi, phi); cc = tkron(chi, chi)
    bud = 0
    for T, P in Pit.items():   # component K = {A} u T, |K| = 1 + |T|
        sp = torch.real(pp.conj() @ P @ pp); sc = torch.real(cc.conj() @ P @ cc)
        coef = 1.0 if len(T) == 0 else (b3 if len(T) == 2 else 0.0)
        bud = bud + coef * torch.sqrt(torch.clamp(sp * sc, min=1e-300))
    return (1 - t) * e / t - (1 - bud)     # >= 0 iff valid
rng = np.random.default_rng(0); best = 9
for s in range(ns):
    def fg(x):
        p = torch.tensor(x, requires_grad=True); v = val(p); v.backward(); return v.item(), p.grad.numpy().copy()
    r = minimize(fg, rng.standard_normal(4 * D), jac=True, method='L-BFGS-B')
    best = min(best, r.fun)
print(f'core1 m={m} d={d} t={t:.4f} b3={b3}: min slack {best:+.3e}')
