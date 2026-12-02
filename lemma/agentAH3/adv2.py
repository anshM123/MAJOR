"""Separated (II'-type) statements at n=3:
   SEP(w, R):  sum_S w_S |zeta_S| <= R(U,V) + sum_S w_S sqrt(E^S_0 E^S_1)
 R = 'DD'  : D_U D_V
 R = 'DK'  : sum_{K odd} D^K_U D^K_V            (<= DD by Cauchy-Schwarz)
 R = 'DKt' : sum_K t^{|K|-1} D^K D^K  (for t-weights)
usage: python3 -I adv2.py <w: T1|T2|T3|t=..> <R> <d> <starts> <seed> [theta]
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, torch
from scipy.optimize import minimize
from core import *
from adv import unpack, make_stat

def Rfun(name, u0, u1, v0, v1, t=1.0):
    if name == 'DD':
        return sqrtp(wedge2(u0, u1)) * sqrtp(wedge2(v0, v1))
    DU = Dcomp(u0, u1); DV = Dcomp(v0, v1)
    if name == 'DK':
        return sum(sqrtp(DU[K]) * sqrtp(DV[K]) for K in DU)
    if name.startswith('Dc'):
        c = float(name[2:])
        return sum((c if len(K) == 3 else 1.0) * sqrtp(DU[K]) * sqrtp(DV[K]) for K in DU)
    if name.startswith('Ds'):   # Ds01c0.5 : sum_{j in sites} D^j D^j + c D^ABC D^ABC
        sites = [int(ch) for ch in name[2:name.index('c')]]; c = float(name[name.index('c')+1:])
        return sum(sqrtp(DU[(j,)]) * sqrtp(DV[(j,)]) for j in sites) + c * sqrtp(DU[(0,1,2)]) * sqrtp(DV[(0,1,2)])
    if name == 'Dmix':   # max_j [ sum_{i!=j} D^i D^i + D^{j|rest} D^{j|rest} ]
        K3 = (0, 1, 2)
        vals = []
        for j in range(3):
            v = sum(sqrtp(DU[(i,)]) * sqrtp(DV[(i,)]) for i in range(3) if i != j)
            v = v + sqrtp(DU[(j,)] + DU[K3]) * sqrtp(DV[(j,)] + DV[K3])
            vals.append(v)
        return torch.stack(vals).max() if isinstance(u0, torch.Tensor) else max(vals)
    if name == 'DKt':
        return sum(t**(len(K)-1) * sqrtp(DU[K]) * sqrtp(DV[K]) for K in DU)
    raise ValueError

def sep_ratio(p, n, d, w, tau, Rname, theta, t=1.0):
    u0, u1, v0, v1 = unpack(p, n, d, theta)
    zeta, E0, E1 = frame_quantities(u0, u1, v0, v1)
    lhs = sum(w[S] * zeta[S].abs() for S in zeta)
    en = sum(w[S] * sqrtp(E0[S] * E1[S]) for S in zeta)
    R = tau * Rfun(Rname, u0, u1, v0, v1, t)
    return lhs / (R + en + 1e-12)

def search(wname, Rname, n, d, starts, seed, theta=None, verbose=False, maxiter=3000):
    w, tau = make_stat(wname, n)
    t = tau
    rng = np.random.default_rng(seed); D = d**n; best = (-1, None)
    def fg(x):
        p = torch.tensor(x, requires_grad=True)
        r = sep_ratio(p, n, d, w, tau, Rname, theta, t)
        (-r).backward()
        return -r.item(), p.grad.numpy().copy()
    for s in range(starts):
        res = minimize(fg, rng.standard_normal(8*D), jac=True, method='L-BFGS-B', options={'maxiter': maxiter})
        r = -res.fun
        if verbose: print(f'  start {s}: {r:.12f}', flush=True)
        if r > best[0]: best = (r, res.x)
    return best

if __name__ == '__main__':
    wname, Rname, d, starts, seed = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
    theta = float(sys.argv[6]) if len(sys.argv) > 6 else None
    r, x = search(wname, Rname, 3, d, starts, seed, theta)
    print(f'SEP {wname} R={Rname} d={d} theta={theta}: max ratio {r:.12f}')
    np.save(f'best_sep_{wname.replace("/","_")}_{Rname}_d{d}_{theta}.npy', x)
