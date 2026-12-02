"""Adversarial search for weighted AH statements at n sites:
   ratio = sum_S w_S |zeta_S| / (tau*D_U D_V + sqrt(e0 e1)),  e_a = sum_S w_S E^S_a.
usage: python3 -I adv.py <stat> <d> <starts> <seed> [theta]
 stat: t=<val>  (w=t^|S|, tau=t) | T<k> (w=1[|S|<=k], tau=1)
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, torch
from scipy.optimize import minimize
from core import *

def make_stat(name, n):
    if name.startswith('t='):
        t = float(eval(name[2:])); return wt(n, t), t
    if name.startswith('T'):
        k = int(name[1:]); return {S: float(len(S) <= k) for S in subsets(n) if S}, 1.0
    if name.startswith('L'):   # level weights L<a>,<b>,<c> for |S|=1,2,3
        a = [float(eval(x)) for x in name[1:].split(',')]
        return {S: a[len(S)-1] for S in subsets(n) if S}, 1.0
    if name.startswith('S'):   # single sectors listed, e.g. S0 -> only sector (0,)
        sec = [tuple(int(c) for c in part) for part in name[1:].split('_')]
        return {S: float(S in sec) for S in subsets(n) if S}, 1.0
    raise ValueError

def unpack(p, n, d, theta):
    D = d**n
    z = torch.complex(p[:4*D], p[4*D:]).reshape(4, D)
    def frame(a, b):
        a = a / torch.linalg.norm(a)
        if theta is None:
            b = b / torch.linalg.norm(b); return a, b
        b = b - torch.vdot(a, b) * a; b = b / torch.linalg.norm(b)
        return a, np.cos(theta) * a + np.sin(theta) * b
    u0, u1 = frame(z[0], z[1]); v0, v1 = frame(z[2], z[3])
    sh = (d,)*n
    return u0.reshape(sh), u1.reshape(sh), v0.reshape(sh), v1.reshape(sh)

def ratio_fn(p, n, d, w, tau, theta):
    u0, u1, v0, v1 = unpack(p, n, d, theta)
    lhs, en, DD, _, _ = ah_terms(u0, u1, v0, v1, w)
    return lhs / (tau*DD + en + 1e-12)

def search(stat, n, d, starts, seed, theta=None, init=None, maxiter=3000, verbose=False):
    w, tau = make_stat(stat, n)
    rng = np.random.default_rng(seed)
    D = d**n; best = (-1, None)
    def fg(x):
        p = torch.tensor(x, requires_grad=True)
        r = ratio_fn(p, n, d, w, tau, theta)
        (-r).backward()
        return -r.item(), p.grad.numpy().copy()
    for s in range(starts):
        x0 = init[s] if (init is not None and s < len(init)) else rng.standard_normal(8*D)
        try:
            res = minimize(fg, x0, jac=True, method='L-BFGS-B', options={'maxiter': maxiter})
        except Exception as ex:
            continue
        r = -res.fun
        if verbose: print(f'  start {s}: ratio {r:.12f}', flush=True)
        if r > best[0]: best = (r, res.x)
    return best

if __name__ == '__main__':
    stat = sys.argv[1]; d = int(sys.argv[2]); starts = int(sys.argv[3]); seed = int(sys.argv[4])
    theta = float(sys.argv[5]) if len(sys.argv) > 5 else None
    r, x = search(stat, 3, d, starts, seed, theta, verbose=True)
    print(f'{stat} d={d} theta={theta}: max ratio {r:.12f}')
