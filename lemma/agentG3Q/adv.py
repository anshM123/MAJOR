"""Generic adversarial minimiser of F(frame) = sum_S w_S g(P_S) + extra(U,V,P).
Positive weights use joint SL(2) minimisation (ellM), negative weights use exact gtorch.
"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, torch
from scipy.optimize import minimize
from tlib import *
import lib

def run(w, starts=8, seed=0, extra=None, maxiter=2000, x0s=None, verbose=False, exact_extra=None):
    """w: dict S->weight. extra(U,V,P)-> torch scalar added (must be exact-valued).
    Returns best (value, x, U, V) by exact evaluation."""
    rng = np.random.default_rng(seed)
    pos = [S for S in w if w[S] > 0]; neg = [S for S in w if w[S] < 0]
    nf = 64; best = (1e9, None)
    for s in range(starts):
        x0 = x0s[s] if x0s is not None and s < len(x0s) else rng.standard_normal(nf + 8 * len(pos))
        def fg(x):
            p = torch.tensor(x, requires_grad=True)
            U, V = frame_from(p[:nf]); P = Pmats(U, V)
            val = sum(w[S] * ellM(P[S], Mnorm(p[nf + 8*i: nf + 8*i + 8])) for i, S in enumerate(pos))
            val = val + sum(w[S] * gtorch(P[S]) for S in neg)
            if extra is not None: val = val + extra(U, V, P)
            val.backward()
            return val.item(), np.nan_to_num(p.grad.numpy().copy())
        try:
            r = minimize(fg, x0, jac=True, method='L-BFGS-B', options={'maxiter': maxiter})
        except Exception as e:
            print('fail', e); continue
        ex = exact(r.x[:nf], w, exact_extra)
        if verbose: print(f'  start {s}: joint {r.fun:.10f} exact {ex:.10f}', flush=True)
        if ex < best[0]: best = (ex, r.x.copy())
    return best

def frame_np(x):
    U, V = frame_from(torch.tensor(x[:64]))
    return U.numpy(), V.numpy()

def exact(x, w, exact_extra=None):
    U, V = frame_np(x); P = lib.Pmats(U, V)
    v = sum(w[S] * lib.g(P[S]) for S in w)
    if exact_extra is not None: v += exact_extra(U, V, P)
    return v
