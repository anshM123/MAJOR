"""GSL-type statements at n=3:  sum_S w_S ell_S(X W_S Y^dag) >= -2 R(X,Y)   for W_S in SL(2) (or diagonal SL(2)).
ratio = -sum_S w_S ell_S / (2R) ; valid iff ratio <= 1.
usage: python3 -I gsl.py <w> <R> <d> <starts> <seed> [mode: sl|diag|u1]
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, torch
from scipy.optimize import minimize
from core import *
from adv import make_stat
from adv2 import Rfun

def unpackX(p, n, d):
    D = d**n
    z = torch.complex(p[:4*D], p[4*D:8*D]).reshape(4, D)
    sh = (d,)*n
    return [z[0].reshape(sh), z[1].reshape(sh)], [z[2].reshape(sh), z[3].reshape(sh)], p[8*D:]

def Wmat(q, mode):
    if mode == 'sl':
        A = torch.complex(q[:4], q[4:8]).reshape(2, 2)
        A = A - torch.trace(A) / 2 * torch.eye(2, dtype=A.dtype)
        return torch.linalg.matrix_exp(A)
    if mode == 'diag':
        a = torch.complex(q[0], q[1])
        return torch.diag(torch.stack([torch.exp(-a), torch.exp(a)]))
    if mode == 'u1':
        a = torch.complex(torch.zeros((), dtype=q.dtype), q[1])
        return torch.diag(torch.stack([torch.exp(-a), torch.exp(a)]))

def objective(p, n, d, w, tau, Rname, mode, t):
    X, Y, q = unpackX(p, n, d)
    tot = 0
    sec = [S for S in w if w[S] != 0]
    for i, S in enumerate(sec):
        W = Wmat(q[8*i:8*i+8], mode)
        Xw = [W[0, 0]*X[0] + W[1, 0]*X[1], W[0, 1]*X[0] + W[1, 1]*X[1]]
        ell = ell_all(Xw, Y)[S]
        tot = tot + w[S] * ell
    R = tau * Rfun(Rname, X[0], X[1], Y[0], Y[1], t)
    if os.environ.get('GSLDIFF'):
        DD = sqrtp(wedge2(X[0], X[1])) * sqrtp(wedge2(Y[0], Y[1]))
        return (-tot / 2 - R) / (DD + 1e-12)
    return -tot / (2*R + 1e-12)

def search(wname, Rname, n, d, starts, seed, mode='sl', verbose=False, maxiter=4000):
    w, tau = make_stat(wname, n)
    rng = np.random.default_rng(seed); D = d**n
    npar = 8*D + 8*len(w)
    best = (-9, None)
    def fg(x):
        p = torch.tensor(x, requires_grad=True)
        r = objective(p, n, d, w, tau, Rname, mode, tau)
        (-r).backward()
        return -r.item(), p.grad.numpy().copy()
    for s in range(starts):
        x0 = rng.standard_normal(npar); x0[8*D:] *= 0.3
        res = minimize(fg, x0, jac=True, method='L-BFGS-B', options={'maxiter': maxiter})
        r = -res.fun
        if verbose: print(f'  start {s}: {r:.10f}', flush=True)
        if r > best[0]: best = (r, res.x)
    return best

if __name__ == '__main__':
    wname, Rname, d, starts, seed = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
    mode = sys.argv[6] if len(sys.argv) > 6 else 'sl'
    r, x = search(wname, Rname, 3, d, starts, seed, mode)
    print(f'GSL {wname} R={Rname} d={d} mode={mode}: max ratio {r:.10f}', flush=True)
    np.save(f'best_gsl_{wname.replace("/","_")}_{Rname}_d{d}_{mode}.npy', x)
