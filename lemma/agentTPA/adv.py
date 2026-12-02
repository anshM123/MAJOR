"""agentTPA adversarial search (gap > 0 = counterexample).
usage: python3 -I adv.py m d t stmt mode nrand seed [maxiter]
  stmt: any key of STMTS below (P1, Pk, O1, ...)
  modes: tpa      phi0, chi0 free products; phi1, chi1 free
         tpafix   phi0 = |0..0>, chi0 = (x)(cos th_j|0> + sin th_j|1>) with th_j random fixed per start; phi1, chi1 free
         tpareal  as tpa, all four states real
         free     all four free
Structured seeds: anchored (chi0 = phi0) + small/large rotation, phi1/chi1 in {Z, W, GHZ+-, Dicke2, Bell products,
single excitations, 1..1, random}; saved extremisers of agentO1 (cx_*).
"""
import sys, os, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np, torch
from scipy.optimize import minimize
import tpalib as T
import o1lib as L
import tstmts

torch.set_default_dtype(torch.float64)


def prodvec(p, m, d, real=False):
    if real:
        z = p.reshape(m, d).to(torch.complex128)
    else:
        z = torch.complex(p[:m * d], p[m * d:]).reshape(m, d)
    v = None
    for j in range(m):
        a = z[j] / torch.linalg.norm(z[j])
        v = a if v is None else torch.kron(v, a)
    return v.reshape((d,) * m)


def genvec(p, m, d, real=False):
    D = d ** m
    v = p.to(torch.complex128) if real else torch.complex(p[:D], p[D:])
    return (v / torch.linalg.norm(v)).reshape((d,) * m)


class Layout:
    def __init__(self, m, d, mode, th=None):
        self.m, self.d, self.mode, self.th = m, d, mode, th
        D = d ** m
        r = 1 if mode == 'tpareal' else 2
        if mode in ('tpa', 'tpareal'):
            self.sz = [r * m * d, r * D, r * m * d, r * D]
        elif mode == 'tpa3':      # phi0, phi1, chi0 products; chi1 free
            self.sz = [r * m * d, r * m * d, r * m * d, r * D]
        elif mode == 'tpa3b':     # phi0, chi0, chi1 products; phi1 free
            self.sz = [r * m * d, r * D, r * m * d, r * m * d]
        elif mode == 'tpafix':
            self.sz = [0, 2 * D, 0, 2 * D]
        elif mode == 'free':
            self.sz = [2 * D] * 4
        self.n = sum(self.sz)

    def unpack(self, x):
        m, d, mode = self.m, self.d, self.mode
        real = mode == 'tpareal'
        out = []; i = 0
        for k, s in enumerate(self.sz):
            seg = x[i:i + s]; i += s
            if (mode in ('tpa', 'tpareal') and k in (0, 2)) or (mode == 'tpa3' and k < 3) or (mode == 'tpa3b' and k != 1):
                out.append(prodvec(seg, m, d, real))
            elif mode == 'tpafix' and k in (0, 2):
                if k == 0:
                    z = torch.zeros(d ** m, dtype=torch.complex128); z[0] = 1; out.append(z.reshape((d,) * m))
                else:
                    vs = []
                    for th in self.th:
                        a = torch.zeros(d, dtype=torch.complex128); a[0] = np.cos(th); a[1] = np.sin(th); vs.append(a)
                    v = vs[0]
                    for a in vs[1:]:
                        v = torch.kron(v, a)
                    out.append(v.reshape((d,) * m))
            else:
                out.append(genvec(seg, m, d, real))
        return out

    def pack(self, vecs, rng, noise):
        """vecs: 4 numpy vectors (products given as full vectors are re-fitted by their local factors list)."""
        m, d, mode = self.m, self.d, self.mode
        real = mode == 'tpareal'
        xs = []
        for k, (s, v) in enumerate(zip(self.sz, vecs)):
            if s == 0:
                continue
            if (mode in ('tpa', 'tpareal') and k in (0, 2)) or (mode == 'tpa3' and k < 3) or (mode == 'tpa3b' and k != 1):
                if not isinstance(v, list):
                    v = [local(rng.uniform(0, 1.5), d, rng.uniform(0, 6)) for _ in range(m)]
                # v is a list of local factors
                z = np.array(v).reshape(m, d)
                z = z + noise * (rng.standard_normal((m, d)) + (0 if real else 1j) * rng.standard_normal((m, d)))
                xs.append(z.real.reshape(-1) if real else np.concatenate([z.real.reshape(-1), z.imag.reshape(-1)]))
            else:
                w = np.asarray(v).reshape(-1)
                w = w + noise * (rng.standard_normal(d ** m) + (0 if real else 1j) * rng.standard_normal(d ** m))
                xs.append(w.real if real else np.concatenate([w.real, w.imag]))
        return np.concatenate(xs)


def local(th, d, ph=0.0):
    a = np.zeros(d, complex); a[0] = np.cos(th); a[1] = np.sin(th) * np.exp(1j * ph); return a


def seeds(m, d, mode, rng):
    S = L.structured(m, d)
    S['R'] = L.randstate(m, d, rng)
    if m >= 2:
        x = np.zeros(d ** m, complex); x[d ** (m - 1)] = 1; S['eL'] = x.reshape((d,) * m)
    names = list(S)
    out = []
    pairs = [('W', 'W'), ('G', 'G'), ('G', 'G-'), ('W', 'G'), ('1', '1'), ('W', 'D2'), ('D2', 'D2'), ('B0', 'B0'),
             ('B0', 'B1'), ('B1', 'B3'), ('e1', 'W'), ('e1', 'eL'), ('W', '1'), ('G', '1'), ('R', 'R'), ('Z', 'W'),
             ('W', 'Z'), ('B0', 'Z'), ('G-', 'B3')]
    pairs = [p for p in pairs if p[0] in S and p[1] in S]
    for (A, B) in pairs:
        for kind in range(4):
            if kind == 0:
                ths = [0.0] * m; ths2 = [rng.uniform(0, 0.3) for _ in range(m)]
            elif kind == 1:
                ths = [0.0] * m; ths2 = [rng.uniform(0, np.pi / 2) for _ in range(m)]
            elif kind == 2:
                ths = [0.0] * m; ths2 = [0.0] * m; ths2[rng.integers(m)] = rng.uniform(0.2, 1.4)
            else:
                ths = [rng.uniform(0, 0.5) for _ in range(m)]; ths2 = [rng.uniform(0, 0.5) for _ in range(m)]
            a = [local(th, d) for th in ths]; c = [local(th, d) for th in ths2]
            out.append((f'{A}-{B}-k{kind}', a, S[A], c, S[B], ths2))
            out.append((f'{B}-{A}-k{kind}s', a, S[B], c, S[A], ths2))
    return out


def run(m, d, t, stmt, mode, nrand, seed, maxiter=300, quiet=False):
    rng = np.random.default_rng(seed)
    f = tstmts.get(stmt)
    starts = []
    D = d ** m
    for i in range(nrand):
        th = list(rng.uniform(0, np.pi / 2, m))
        starts.append(('rand%d' % i, None, th))
        th = list(rng.uniform(0, 0.3, m))
        starts.append(('nanch%d' % i, 'nanch', th))
    for (nm, a, p1, c, c1, ths2) in seeds(m, d, mode, rng):
        starts.append((nm, (a, p1, c, c1), ths2))
    best = (-1e9, None, None, None); t0 = time.time(); res = []
    for nm, init, th in starts:
        lay = Layout(m, d, mode, th)

        def fg(x):
            p = torch.tensor(x, requires_grad=True)
            vs = lay.unpack(p)
            q = T.q_all(*vs, m, d, t)
            v = f(q, t, vs)
            (-v).backward()
            return -v.item(), np.nan_to_num(p.grad.numpy().copy())
        if init is None:
            x0 = rng.standard_normal(lay.n)
        elif init == 'nanch':
            z = np.zeros(d ** m, complex); z[0] = 1
            a = [local(0, d)] * m
            x0 = lay.pack([a, z + 0.4 * L.randstate(m, d, rng).reshape(-1), [local(x, d) for x in th],
                           z + 0.4 * L.randstate(m, d, rng).reshape(-1)], rng, 0.05)
        else:
            a, p1, c, c1 = init
            x0 = lay.pack([a, p1, c, c1], rng, 0.02)
        try:
            r = minimize(fg, x0, jac=True, method='L-BFGS-B', options={'maxiter': maxiter})
        except Exception as ex:
            if not quiet:
                print('ERR', nm, ex)
            continue
        res.append((nm, -r.fun))
        if -r.fun > best[0]:
            best = (-r.fun, r.x, nm, th)
    top = sorted(res, key=lambda a: -a[1])[:3]
    print(f'ADV m={m} d={d} t={t:.4f} stmt={stmt} mode={mode}: max gap {best[0]:+.3e} (from {best[2]}); top3 '
          f'{[(a, float("%.3g" % b)) for a, b in top]}; {len(starts)} starts {time.time()-t0:.0f}s', flush=True)
    return best


if __name__ == '__main__':
    a = sys.argv
    m, d, t, stmt, mode, nrand, seed = int(a[1]), int(a[2]), float(eval(a[3])), a[4], a[5], int(a[6]), int(a[7])
    mi = int(a[8]) if len(a) > 8 else 300
    b = run(m, d, t, stmt, mode, nrand, seed, mi)
    if b[0] > 1e-7:
        lay = Layout(m, d, mode, b[3])
        vs = lay.unpack(torch.tensor(b[1]))
        np.save(os.path.join(HERE, f'cx_{stmt}_{mode}_m{m}_d{d}_t{t:.3f}.npy'),
                np.stack([v.detach().numpy().reshape(-1) for v in vs]))
