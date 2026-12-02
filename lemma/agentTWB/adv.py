"""Adversarial L-BFGS search for  excess = -(1/2) sum_S w_S g(P_S) - B   (or AH / SEP forms) over orthonormal frames.
usage: python3 -I adv.py n d t form kind nrand seed [maxiter] [noise]
  kind: tw (t-weighted components), site, DK, or 'c:<c1>,<c3>,<c5>' explicit coefficients per |K|
Seeds: all structured families (d=2; embedded for d=3 at n=3) with noise, random frames, and random frames with fixed
overlap angle between span U and span V.
"""
import sys, os, time; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, torch
from scipy.optimize import minimize
import twb
from fams import families

def parse_kind(k, n):
    if k.startswith('c:'):
        c = [float(eval(x)) for x in k[2:].split(',')]
        return {2 * i + 1: c[i] for i in range(len(c))}
    return k

def embed(x, n, d):
    """qubit vector (2^n) -> qudit (d^n)."""
    if d == 2: return x
    out = np.zeros((d,) * n, dtype=complex); out[(slice(0, 2),) * n] = x.reshape((2,) * n); return out.reshape(-1)

def seeds(n, d, rng, noise):
    out = []
    for nm, f in families(n).items():
        z = np.stack([embed(np.asarray(v, dtype=complex), n, d) for v in f])
        z = z + noise * (rng.standard_normal(z.shape) + 1j * rng.standard_normal(z.shape))
        out.append((nm, np.concatenate([z.real.reshape(-1), z.imag.reshape(-1)])))
    return out

def overlap_frame(n, d, rng, theta):
    D = d ** n
    Z = rng.standard_normal((D, 4)) + 1j * rng.standard_normal((D, 4)); Q, _ = np.linalg.qr(Z)
    u0, u1, w0, w1 = Q.T
    v0 = np.cos(theta) * u0 + np.sin(theta) * w0; v1 = np.cos(theta) * u1 + np.sin(theta) * w1
    return twb.pack(u0, u1, v0, v1)

def run(n, d, t, form, kind, nrand, seed, maxiter=800, noise=0.05, verbose=True, only=None):
    rng = np.random.default_rng(seed); D = d ** n; kd = parse_kind(kind, n)
    def fg(x):
        p = torch.tensor(x, requires_grad=True)
        U, V = twb.frame_t(p, n, d)
        v = twb.excess(U, V, n, t, form, kd); (-v).backward()
        return -v.item(), np.nan_to_num(p.grad.numpy().copy())
    starts = [('rand%d' % i, rng.standard_normal(8 * D)) for i in range(nrand)]
    starts += [('ovl%.2f' % th, overlap_frame(n, d, rng, th)) for th in ([0.3, 1.0] if nrand > 0 else [])]
    starts += seeds(n, d, rng, noise)
    if only: starts = [s for s in starts if any(s[0].startswith(o) for o in only)]
    best = (-1e9, None, None); t0 = time.time(); allres = []
    for nm, x0 in starts:
        try:
            res = minimize(fg, x0, jac=True, method='L-BFGS-B', options={'maxiter': maxiter})
        except Exception as ex:
            print('  fail', nm, ex); continue
        allres.append((nm, -res.fun))
        if -res.fun > best[0]: best = (-res.fun, res.x, nm)
    if verbose:
        top = sorted(allres, key=lambda a: -a[1])[:3]
        print(f'ADV n={n} d={d} t={t:.4f} form={form} budget={kind}: max excess {best[0]:+.3e} (from {best[2]}); '
              f'top3 {[(a, round(b, 6)) for a, b in top]}; {len(allres)} starts, {time.time()-t0:.0f}s', flush=True)
    return best

if __name__ == '__main__':
    a = sys.argv
    n, d, t = int(a[1]), int(a[2]), float(eval(a[3])); form, kind = a[4], a[5]; nrand, seed = int(a[6]), int(a[7])
    maxiter = int(a[8]) if len(a) > 8 else 800; noise = float(a[9]) if len(a) > 9 else 0.05
    only = os.environ.get('ONLY'); only = only.split(',') if only else None
    b = run(n, d, t, form, kind, nrand, seed, maxiter, noise, only=only)
    if b[1] is not None:
        np.save(f'best_n{n}_d{d}_t{a[3].replace("/","_")}_{form}_{kind.replace(":","").replace(",","_")}.npy', b[1])
