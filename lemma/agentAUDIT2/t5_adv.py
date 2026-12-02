# Adversarial searches (own code) for: Theorem 2 split form, AMAH_2(t) (diag and trace forms), AMAH_2(0) / strong FP1.
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import torch, math, time
torch.set_num_threads(1)
from core import *
from adv import unit, perp, maximize

def basis(d, i, j): M = torch.zeros(d, d, dtype=CD); M[i, j] = 1; return M
def anchors_named(name, d, g):
    s2 = 1 / math.sqrt(2)
    if name == 'bell':      # phi+ vs psi+
        return s2 * (basis(d, 0, 0) + basis(d, 1, 1)), s2 * (basis(d, 0, 1) + basis(d, 1, 0))
    if name == 'bell_eq':   # u0 = v0 = phi+
        a = s2 * (basis(d, 0, 0) + basis(d, 1, 1)); return a, a.clone()
    if name == 'ghz':       # maximally entangled vs shifted maximally entangled
        u = sum(basis(d, i, i) for i in range(d)) / math.sqrt(d)
        v = sum(basis(d, i, (i + 1) % d) for i in range(d)) / math.sqrt(d); return u, v
    if name == 'ghz_eq':
        u = sum(basis(d, i, i) for i in range(d)) / math.sqrt(d); return u, u.clone()
    if name == 'prodov':    # product anchors with overlaps 0.6, 0.8 (open class in AMAH2 sec 4)
        a = torch.zeros(d, dtype=CD); a[0] = 1
        b = torch.zeros(d, dtype=CD); b[0] = 0.6; b[1] = 0.8
        a2 = torch.zeros(d, dtype=CD); a2[0] = 1
        b2 = torch.zeros(d, dtype=CD); b2[0] = 0.8; b2[2 % d] = 0.6
        return torch.outer(a, a2), torch.outer(b, b2)
    if name == 'ent_ov':    # entangled anchors with fixed overlap 0.5
        u = (basis(d, 0, 0) + basis(d, 1, 1)) * s2
        w = (basis(d, 0, 1) - basis(d, 1, 0) + basis(d, 2 % d, 2 % d)) / math.sqrt(3)
        w = unit(perp(w, u)); return u, 0.5 * u + math.sqrt(0.75) * w
    raise ValueError

def make_fun(obj, d, K, anc, mode, cc, face):
    n = d * d
    def cm(p, i): return torch.complex(p[2 * n * i: 2 * n * i + n], p[2 * n * i + n: 2 * n * (i + 1)]).reshape(d, d)
    def fun(p):
        if anc is None: u0, v0 = cm(p, 0), cm(p, 1); off = 2
        else: u0, v0 = anc; off = 0
        us = [cm(p, off + k) for k in range(K)]; vs = [cm(p, off + K + k) for k in range(K)]
        if mode == 'ovl':
            u0n, v0n = unit(u0), unit(v0)
            us = [cc[0] * u0n + math.sqrt(1 - cc[0] ** 2) * unit(perp(u, u0n)) for u in us]
            vs = [cc[1] * v0n + math.sqrt(1 - cc[1] ** 2) * unit(perp(v, v0n)) for v in vs]
        if mode == 'oo':  # fixed overlaps AND orthonormal perpendicular parts: family rank = K forced
            u0n, v0n = unit(u0), unit(v0)
            Wu = torch.linalg.qr(torch.stack([perp(u, u0n).flatten() for u in us], 1))[0]
            Wu = torch.linalg.qr(Wu - u0n.flatten()[:, None] * (u0n.flatten().conj() @ Wu)[None, :])[0]
            Wv = torch.linalg.qr(torch.stack([perp(v, v0n).flatten() for v in vs], 1))[0]
            Wv = torch.linalg.qr(Wv - v0n.flatten()[:, None] * (v0n.flatten().conj() @ Wv)[None, :])[0]
            us = [cc[0] * u0n + math.sqrt(1 - cc[0] ** 2) * Wu[:, k].reshape(d, d) for k in range(K)]
            vs = [cc[1] * v0n + math.sqrt(1 - cc[1] ** 2) * Wv[:, k].reshape(d, d) for k in range(K)]
        if face:  # family member 0 is exactly the anchor (face u^1 = u0, v^1 = v0)
            us[0] = u0; vs[0] = v0 if face == 2 else vs[0]
        if obj == 'split':
            return split_terms(u0, us, v0, vs)
        t = float(obj[1:]) if obj[0] in 'dT' else None
        if obj[0] == 'd':
            l, _, r = amah_terms(u0, us, v0, vs, t); return l, r
        if obj[0] == 'T':
            _, l, r = amah_terms(u0, us, v0, vs, t); return l, r
        if obj == 'fp1':  # AMAH_2(0) trace form
            DU = torch.sqrt(sum(Dsq(u0, u) for u in us)); DV = torch.sqrt(sum(Dsq(v0, v) for v in vs))
            l = tnorm(Zmat('A', u0, us, v0, vs)) + tnorm(Zmat('B', u0, us, v0, vs))
            e0 = E('A', u0, v0) + E('B', u0, v0); e1 = sum(E('A', a, b) + E('B', a, b) for a in us for b in vs)
            return l, DU * DV + torch.sqrt(e0 * e1)
    npar = 2 * n * (2 * K + (2 if anc is None else 0))
    return fun, npar

if __name__ == '__main__':
    ONLY = os.environ.get('ONLY')
    obj = sys.argv[1]; d = int(sys.argv[2]); K = int(sys.argv[3]); nseeds = int(sys.argv[4]) if len(sys.argv) > 4 else 3
    g = torch.Generator().manual_seed(1000 * d + 10 * K + len(obj))
    configs = [('free', None, None, 0), ('ovl', None, (0.3, 0.6), 0), ('ovl', None, (0.7, 0.2), 0), ('ovl', None, (0.9, 0.9), 0),
               ('free', 'bell', None, 0), ('ovl', 'bell', (0.5, 0.5), 0), ('free', 'bell_eq', None, 0), ('free', 'ghz', None, 0),
               ('ovl', 'ghz', (0.4, 0.8), 0), ('free', 'ghz_eq', None, 0), ('free', 'prodov', None, 0), ('ovl', 'prodov', (0.6, 0.6), 0),
               ('free', 'ent_ov', None, 0), ('oo', None, (0.3, 0.6), 0), ('oo', None, (0.9, 0.9), 0), ('oo', None, (0.0, 0.0), 0),
               ('oo', 'bell', (0.5, 0.5), 0), ('oo', 'prodov', (0.6, 0.6), 0), ('oo', 'ghz', (0.2, 0.2), 0), ('oo', 'ent_ov', (0.7, 0.4), 0), ('free', None, None, 1), ('free', 'bell', None, 2), ('nearu0', None, None, 0)]
    overall = 1e9
    for mode, an, cc, face in configs:
        if face and K == 1: continue
        if ONLY and mode != ONLY: continue
        anc = anchors_named(an, d, g) if an else None
        fun, npar = make_fun(obj, d, K, anc, mode if mode in ('ovl', 'oo') else 'free', cc, face)
        best = -1
        for s in range(nseeds):
            x0 = torch.randn(npar, generator=g)
            if mode == 'nearu0':  # family initialised close to the anchors
                n = d * d
                x0[2 * n * 2:] = 0
                for k in range(K):
                    x0[2 * n * (2 + k): 2 * n * (3 + k)] = x0[0: 2 * n] * (1 + 0.3 * k) + 1e-3 * torch.randn(2 * n, generator=g)
                    x0[2 * n * (2 + K + k): 2 * n * (3 + K + k)] = x0[2 * n: 4 * n] * (1 - 0.2 * k) + 1e-3 * torch.randn(2 * n, generator=g)
            rat, gap, p = maximize(fun, npar, x0=x0, iters=300)
            best = max(best, rat)
        overall = min(overall, 1 - best)
        print(f'{obj} d={d} K={K} mode={mode:6s} anchors={str(an):8s} ovl={cc} face={face}: max LHS/RHS - 1 = {best - 1:+.3e}', flush=True)
    print(f'== {obj} d={d} K={K}: worst (1 - max ratio) = {overall:+.3e}')
