"""Adversarial search, CGSL_n(t)-type statement with general level weights and budget.
   excess = -(1/2) sum_S w_S g(P_S) - R(U,V)    (valid iff excess <= 0; orthonormal frames, D_U=D_V=1)
   w_S = t^{|S|-1} by default, or level weights 'L<w1>,<w2>,<w3>'
   R: 'DD' or 'c1,c3' meaning sum_j D^jD^j*c1 + c3 * D^ABC D^ABC  (n=3)
usage: python3 -I adv.py <w> <R> <d> <nrand> <seed> [n]
"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, torch
from scipy.optimize import minimize
from lib import *

def weights(wname, n):
    if wname.startswith('t='):
        t = float(eval(wname[2:])); return {S: t ** (len(S) - 1) for S in nonempty(n)}
    if wname.startswith('L'):
        a = [float(eval(x)) for x in wname[1:].split(',')]; return {S: a[len(S) - 1] for S in nonempty(n)}
    raise ValueError

def parseR(Rname):
    if Rname == 'DD': return 'DD'
    c = [float(x) for x in Rname.split(',')]
    return {1: c[0], 3: c[1], 5: c[2] if len(c) > 2 else 0.0}

def excess(p, n, d, w, coef):
    U, V = frame_t(p, n, d)
    P = Pmats_t(U, V, n, d, [S for S in w if w[S] != 0])
    lhs = sum(w[S] * gtorch(P[S]) for S in P)
    return -lhs / 2 - budget_t(U, V, n, d, coef)

def seeds(n, d, rng):
    out = []
    def pack(U, V):
        z = np.stack([U[0], U[1], V[0], V[1]]); z = z + 0.03 * (rng.standard_normal(z.shape) + 1j * rng.standard_normal(z.shape))
        return np.concatenate([z.real.reshape(-1), z.imag.reshape(-1)])
    if n == 3:
        for name, (U, V) in families(d).items(): out.append(pack(U, V))
    if n == 4 and d == 2:
        for name, (U, V) in families4(d).items(): out.append(pack(U, V))
    return out

def run(wname, Rname, d, nrand, seed, n=3, verbose=True, maxiter=1500):
    w = weights(wname, n); coef = parseR(Rname); rng = np.random.default_rng(seed); D = d ** n
    def fg(x):
        p = torch.tensor(x, requires_grad=True); v = excess(p, n, d, w, coef); (-v).backward()
        return -v.item(), np.nan_to_num(p.grad.numpy().copy())
    best = (-1e9, None)
    for x0 in [rng.standard_normal(8 * D) for _ in range(nrand)] + seeds(n, d, rng):
        try:
            res = minimize(fg, x0, jac=True, method='L-BFGS-B', options={'maxiter': maxiter})
        except Exception as ex:
            continue
        if -res.fun > best[0]: best = (-res.fun, res.x)
    if verbose: print(f'ADV w={wname} R={Rname} d={d} n={n}: max excess {best[0]:+.3e}', flush=True)
    return best

if __name__ == '__main__':
    a = sys.argv; n = int(a[6]) if len(a) > 6 else 3
    b = run(a[1], a[2], int(a[3]), int(a[4]), int(a[5]), n)
    np.save(f'adv_{a[1].replace("/","_")}_{a[2]}_d{a[3]}_n{n}.npy', b[1])
