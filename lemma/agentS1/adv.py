"""Adversarial search for three-state statements (maximize gap; gap > 0 = counterexample).
usage: python3 -I adv.py m d t stmt mode nrand seed [maxiter]
  mode: free  (phi, chi0, chi1 all optimized)  |  prod (phi = |0...0> fixed product)
  stmt: a key of statements() below.
Starts: random, near-product, structured (W, Dicke, GHZ, Bell products, |0>), cx_S30_m4 (m=4,d=2), plus noise.
"""
import sys, os, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np, torch
from scipy.optimize import minimize
import s1lib as L
import stmts

def unpack(x, m, d, mode):
    D = d ** m
    k = 3 if mode == 'free' else 2
    z = torch.complex(x[:k * D], x[k * D:]).reshape(k, D)
    vs = [(v / torch.linalg.norm(v)).reshape((d,) * m) for v in z]
    if mode == 'prod':
        zero = torch.zeros(D, dtype=torch.complex128); zero[0] = 1
        vs = [zero.reshape((d,) * m)] + vs
    return vs

def pack(vecs, mode):
    vecs = vecs if mode == 'free' else vecs[1:]
    z = np.stack([np.asarray(v, dtype=complex) for v in vecs])
    return np.concatenate([z.real.reshape(-1), z.imag.reshape(-1)])

def structured(m, d):
    Z = L.zeros(m, d); W = L.wst(m, d); G = L.ghz(m, d); G2 = L.ghz(m, d, -1)
    out = {'0WW': [Z, W, W], '0W0': [Z, W, Z], '00W': [Z, Z, W], 'WW0': [W, W, Z], '0GG': [Z, G, G], '0GG-': [Z, G, G2],
           'G0G': [G, Z, G], 'GGG-': [G, G, G2], 'W0W': [W, Z, W], 'WWW': [W, W, W], '0WG': [Z, W, G], 'GWW': [G, W, W]}
    if m >= 2:
        D2 = L.dicke(m, 2, d) if d == 2 or True else None
        out.update({'0DD': [Z, D2, D2], '0WD': [Z, W, D2], 'D0D': [D2, Z, D2], 'DWW': [D2, W, W]})
        B0, B1, B2 = L.bellprod(m, d, 0), L.bellprod(m, d, 1), L.bellprod(m, d, 2)
        out.update({'0BB': [Z, B0, B0], '0B0B1': [Z, B0, B1], 'B00': [B0, Z, Z], 'B0B': [B0, Z, B0], 'BBB2': [B0, B0, B2],
                    '0WB': [Z, W, B1], 'B2B1B1': [B2, B1, B1]})
    return out

def run(m, d, t, stmt, mode, nrand, seed, maxiter=400, verbose=False):
    rng = np.random.default_rng(seed); D = d ** m
    f = stmts.get(stmt)
    def fg(x):
        p = torch.tensor(x, requires_grad=True)
        vs = unpack(p, m, d, mode)
        v = f(L.quantities(*vs, m, d, t), t)
        (-v).backward()
        g = p.grad.numpy().copy()
        return -v.item(), np.nan_to_num(g)
    starts = []
    for i in range(nrand):
        starts.append(('rand%d' % i, pack([L.randstate(m, d, rng) for _ in range(3)], mode)))
        eps = [0.05, 0.2, 0.5][i % 3]
        base = [L.zeros(m, d) + eps * (rng.standard_normal(D) + 1j * rng.standard_normal(D)) for _ in range(3)]
        starts.append(('nprod%d' % i, pack(base, mode)))
        pr = L.randprod(m, d, rng)
        starts.append(('rprod%d' % i, pack([pr, pr + eps * L.randstate(m, d, rng), pr + eps * L.randstate(m, d, rng)], mode)))
    for nm, vs in structured(m, d).items():
        for s in range(2):
            starts.append((nm + '~%d' % s, pack([v + 0.03 * (s + 1) * (rng.standard_normal(D) + 1j * rng.standard_normal(D)) for v in vs], mode)))
    if m == 4 and d == 2:
        x = np.load(os.path.join(HERE, '..', 'agentOVR', 'cx_S30_m4.npy'))
        z = (x[:4 * 16] + 1j * x[4 * 16:]).reshape(4, 16)
        vs = [L.zeros(4), z[2] / np.linalg.norm(z[2]), z[3] / np.linalg.norm(z[3])]
        starts.append(('cxS30', pack(vs, mode)))
        vf = [z[0] / np.linalg.norm(z[0]), z[2] / np.linalg.norm(z[2]), z[3] / np.linalg.norm(z[3])]
        starts.append(('cxS30b', pack(vf, mode)))
    best = (-1e9, None, None); t0 = time.time(); res = []
    for nm, x0 in starts:
        try:
            r = minimize(fg, x0, jac=True, method='L-BFGS-B', options={'maxiter': maxiter})
        except Exception as ex:
            continue
        res.append((nm, -r.fun))
        if -r.fun > best[0]:
            best = (-r.fun, r.x, nm)
    top = sorted(res, key=lambda a: -a[1])[:3]
    print(f'ADV m={m} d={d} t={t:.4f} stmt={stmt} mode={mode}: max gap {best[0]:+.3e} (from {best[2]}); top3 '
          f'{[(a, float("%.3g" % b)) for a, b in top]}; {len(starts)} starts {time.time()-t0:.0f}s', flush=True)
    return best

if __name__ == '__main__':
    a = sys.argv
    m, d, t, stmt, mode, nrand, seed = int(a[1]), int(a[2]), float(eval(a[3])), a[4], a[5], int(a[6]), int(a[7])
    mi = int(a[8]) if len(a) > 8 else 400
    b = run(m, d, t, stmt, mode, nrand, seed, mi)
    if b[0] > 1e-7:
        np.save(os.path.join(HERE, f'cx_{stmt}_{mode}_m{m}_d{d}.npy'), b[1])
