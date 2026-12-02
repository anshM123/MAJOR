"""agentTPA: adversarial bug-check of the PROVED classes (random + near-trivial starts).
usage: python3 -I advx.py mode m d t nstart seed
 modes:
  tpa1s   phi0 = a (x) |0..0>, chi0 = c (x) |0..0>  (one non-anchored site), phi1, chi1 free          [Theorem 2]
  split   m = 3: phi0, chi0 products with chi0 = phi0 on site 1; phi1 = (2-site on {0,1}) (x) (site 2); chi1 free
          (each phi1-block contains one non-anchored site)                                             [Corollary 2.1]
  tpa3    phi0, phi1, chi0 products, chi1 free                                                          [Corollary 1.1]
  hs      t <= 1/sqrt2: phi0 = phi (x) a, phi1 = phi (x) b (phi on m-1 sites free), chi0 = chi (x) c, chi1 free;
          statement O1                                                                                  [Corollary 1.2]
prints max P1 gap (O1 gap for mode hs)."""
import sys, os
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np, torch
from scipy.optimize import minimize
import tpalib as T
torch.set_default_dtype(torch.float64)


def cv(p):
    n = p.shape[0] // 2
    v = torch.complex(p[:n], p[n:])
    return v / torch.linalg.norm(v)


def kr(vs):
    out = vs[0]
    for v in vs[1:]:
        out = torch.kron(out, v)
    return out


def build(mode, x, m, d):
    D = d ** m
    e0 = torch.zeros(d, dtype=torch.complex128); e0[0] = 1
    if mode == 'tpa1s':
        a, c = cv(x[:2 * d]), cv(x[2 * d:4 * d]); f, g = cv(x[4 * d:4 * d + 2 * D]), cv(x[4 * d + 2 * D:])
        z = kr([e0] * (m - 1))
        return [kr([a, z]), f, kr([c, z]), g], 4 * d + 4 * D
    if mode == 'split':
        assert m == 3
        loc = [cv(x[2 * d * j:2 * d * (j + 1)]) for j in range(5)]   # a0 a1 a2 c0 c2
        o = 10 * d
        f01 = cv(x[o:o + 2 * d * d]); o += 2 * d * d
        f2 = cv(x[o:o + 2 * d]); o += 2 * d
        g = cv(x[o:o + 2 * D]); o += 2 * D
        return [kr([loc[0], loc[1], loc[2]]), kr([f01, f2]), kr([loc[3], loc[1], loc[4]]), g], o
    if mode == 'tpa3':
        loc = [cv(x[2 * d * j:2 * d * (j + 1)]) for j in range(3 * m)]
        o = 6 * d * m
        g = cv(x[o:o + 2 * D]); o += 2 * D
        return [kr(loc[:m]), kr(loc[m:2 * m]), kr(loc[2 * m:]), g], o
    if mode == 'hs':
        Dp = d ** (m - 1)
        ph = cv(x[:2 * Dp]); ch = cv(x[2 * Dp:4 * Dp]); o = 4 * Dp
        a, b, c = cv(x[o:o + 2 * d]), cv(x[o + 2 * d:o + 4 * d]), cv(x[o + 4 * d:o + 6 * d]); o += 6 * d
        g = cv(x[o:o + 2 * D]); o += 2 * D
        return [kr([ph, a]), kr([ph, b]), kr([ch, c]), g], o
    raise ValueError(mode)


def run(mode, m, d, t, ns, seed):
    rng = np.random.default_rng(seed)
    _, n = build(mode, torch.ones(100000), m, d)
    key = 'O1' if mode == 'hs' else 'P1'
    def fg(z):
        p = torch.tensor(z, requires_grad=True)
        vs, _ = build(mode, p, m, d)
        q = T.q_all(*[v.reshape((d,) * m) for v in vs], m, d, t)
        v = q[key]; (-v).backward()
        return -v.item(), np.nan_to_num(p.grad.numpy().copy())
    best = -1e9
    for k in range(ns):
        x0 = rng.standard_normal(n)
        if k % 2 == 1:      # near the trivial equality point phi1 ~ phi0, chi1 ~ chi0: start from aligned vectors + noise
            x0 = x0 * 0.3 + 1.0
        r = minimize(fg, x0, jac=True, method='L-BFGS-B', options={'maxiter': 800})
        best = max(best, -r.fun)
    print(f'ADVX mode={mode} m={m} d={d} t={t:.4f}: max {key} gap {best:+.3e} ({ns} starts)', flush=True)


if __name__ == '__main__':
    a = sys.argv
    run(a[1], int(a[2]), int(a[3]), float(eval(a[4])), int(a[5]), int(a[6]))
