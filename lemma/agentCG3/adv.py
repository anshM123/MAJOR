"""Adversarial search: min over frames of sum_S w_S g(P_S)  (CGSL-type claim: >= -2).
usage: python3 -I adv.py <n> <d> <wspec> <starts> <seed>   wspec: t=0.5 | G1 | G2 | G3 | L<a>,<b>,<c>
"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, torch
from scipy.optimize import minimize
from core import *
torch.set_num_threads(1)

def wspec(s, n):
    if s.startswith('t='): return weights_t(n, float(eval(s[2:])))
    if s.startswith('G'): return weights_G(n, int(s[1:]))
    if s.startswith('L'):
        a = [float(eval(x)) for x in s[1:].split(',')]; return {S: a[len(S)-1] for S in nonempty(n)}
    raise ValueError(s)

def run(n, d, w, starts, seed, maxiter=3000, x0s=None, verbose=False):
    rng = np.random.default_rng(seed); secs = [S for S in w if w[S] != 0]
    D = d ** n; nf = 8 * D; best = (9, None)
    for s in range(starts):
        x0 = x0s[s] if x0s is not None and s < len(x0s) else rng.standard_normal(nf + 8 * len(secs))
        def fg(x):
            p = torch.tensor(x, requires_grad=True)
            U, V = frame_from(p[:nf], n, d); P = Pmats(U, V, n)
            val = sum(w[S] * ellM(P[S], Mnorm(p[nf + 8*i: nf + 8*i + 8])) for i, S in enumerate(secs))
            val.backward(); g = p.grad.numpy().copy()
            return val.item(), np.nan_to_num(g)
        try:
            r = minimize(fg, x0, jac=True, method='L-BFGS-B', options={'maxiter': maxiter})
        except Exception as e:
            print('fail', e); continue
        U, V = frame_from(torch.tensor(r.x[:nf]), n, d); P = Pmats(U, V, n)
        ex = sum(w[S] * gval(P[S]) for S in secs)
        if verbose: print(f'  start {s}: joint {r.fun:.10f} exact {ex:.10f}', flush=True)
        if ex < best[0]: best = (ex, r.x.copy())
    return best

if __name__ == '__main__':
    n, d = int(sys.argv[1]), int(sys.argv[2]); ws = sys.argv[3]; starts, seed = int(sys.argv[4]), int(sys.argv[5])
    w = wspec(ws, n)
    v, x = run(n, d, w, starts, seed, verbose=True)
    tag = ws.replace('=', '').replace('/', '_').replace(',', '_')
    np.save(f'best_{n}_{d}_{tag}_{seed}.npy', x)
    print(f'n={n} d={d} {ws}: min sum w g = {v:.10f}   (claim >= -2; slack {v+2:.3e})', flush=True)
