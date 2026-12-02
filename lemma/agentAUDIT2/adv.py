import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import torch, math
from core import *

def unit(x):
    return x / torch.sqrt(ip(x, x).real)

def perp(x, a):
    a = unit(a)
    return x - ip(a, x) * a

def build(p, dA, dB, K, mode, c=None, anchors=None):
    """p: real parameter vector. Returns u0, us, v0, vs.
    mode 'free': all free. 'ovl': unit vectors with |<u0,u^k>|=c[0], |<v0,v^k>|=c[1].
    anchors: optional fixed (u0,v0) (then only family is free)."""
    n = dA * dB
    def cm(i):
        return torch.complex(p[2 * n * i: 2 * n * i + n], p[2 * n * i + n: 2 * n * (i + 1)]).reshape(dA, dB)
    if anchors is None:
        u0, v0 = cm(0), cm(1); off = 2
    else:
        u0, v0 = anchors; off = 0
    us = [cm(off + k) for k in range(K)]
    vs = [cm(off + K + k) for k in range(K)]
    if mode == 'ovl':
        u0, v0 = unit(u0), unit(v0)
        us = [c[0] * u0 + math.sqrt(1 - c[0] ** 2) * unit(perp(u, u0)) for u in us]
        vs = [c[1] * v0 + math.sqrt(1 - c[1] ** 2) * unit(perp(v, v0)) for v in vs]
    return u0, us, v0, vs

def nparams(dA, dB, K, anchors=None):
    return 2 * dA * dB * (2 * K + (0 if anchors is not None else 2))

def maximize(fun, npar, x0=None, iters=300, gen=None):
    """maximize fun(p) = (lhs, rhs) -> lhs/rhs with L-BFGS; keeps the best finite point seen.
    returns (best ratio, rhs-lhs at best, params). Best point is re-evaluated without grad."""
    p = (x0.clone() if x0 is not None else torch.randn(npar, generator=gen)).requires_grad_(True)
    opt = torch.optim.LBFGS([p], lr=0.5, max_iter=iters, line_search_fn='strong_wolfe', tolerance_grad=1e-12, tolerance_change=1e-15)
    best = {'r': -1.0, 'p': p.detach().clone()}
    def closure():
        opt.zero_grad()
        l, r = fun(p)
        rat = l / (r + 1e-14)
        if torch.isfinite(rat) and rat.item() > best['r']:
            best['r'] = rat.item(); best['p'] = p.detach().clone()
        loss = -rat
        loss.backward()
        if not torch.isfinite(p.grad).all():
            p.grad = torch.nan_to_num(p.grad, nan=0.0, posinf=0.0, neginf=0.0)
        return loss
    try:
        opt.step(closure)
    except Exception:
        pass
    with torch.no_grad():
        l, r = fun(best['p'])
    return (l / r).item(), (r - l).item(), best['p']
