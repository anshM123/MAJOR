"""agentO1B library.  Builds on o1lib (copied from agentO1; same conventions).

Extra: real-qubit decompositions (Pauli / Fierz pictures), and a generic adversarial driver.
States are arrays shape (d,)*m.  Statement functions take (vecs, m, d, t) -> gap (>0 = violation), torch-differentiable.
"""
import sys, os, time, itertools
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np, torch
from scipy.optimize import minimize
import o1lib as L
torch.set_default_dtype(torch.float64)

# ------------------------------------------------------------------ parametrisations
def unpack(x, m, d, kinds):
    """kinds: list of 'g' (general complex), 'r' (general real), 'p' (complex product), 'q' (real product),
    'z' (|0..0>), or ('same', i) to copy vector i."""
    out = []; i = 0; D = d ** m
    for k in kinds:
        if isinstance(k, tuple):
            out.append(out[k[1]]); continue
        if k == 'g':
            seg = x[i:i + 2 * D]; i += 2 * D
            v = torch.complex(seg[:D], seg[D:])
        elif k == 'r':
            seg = x[i:i + D]; i += D
            v = torch.complex(seg, torch.zeros_like(seg))
        elif k in ('p', 'q'):
            if k == 'p':
                seg = x[i:i + 2 * m * d]; i += 2 * m * d
                z = torch.complex(seg[:m * d], seg[m * d:]).reshape(m, d)
            else:
                seg = x[i:i + m * d]; i += m * d
                z = torch.complex(seg, torch.zeros_like(seg)).reshape(m, d)
            v = None
            for j in range(m):
                a = z[j] / torch.linalg.norm(z[j])
                v = a if v is None else torch.kron(v, a)
        elif k == 'z':
            v = torch.zeros(D, dtype=torch.complex128); v[0] = 1
        v = v / torch.linalg.norm(v)
        out.append(v.reshape((d,) * m))
    return out


def nparams(m, d, kinds):
    D = d ** m
    s = 0
    for k in kinds:
        if isinstance(k, tuple) or k == 'z':
            continue
        s += {'g': 2 * D, 'r': D, 'p': 2 * m * d, 'q': m * d}[k]
    return s


def pack(vecs, m, d, kinds, rng, noise):
    xs = []
    for k, v in zip(kinds, vecs):
        if isinstance(k, tuple) or k == 'z':
            continue
        v = np.asarray(v).reshape(-1)
        if k == 'g':
            v = v + noise * (rng.standard_normal(v.size) + 1j * rng.standard_normal(v.size))
            xs.append(np.concatenate([v.real, v.imag]))
        elif k == 'r':
            xs.append(v.real + noise * rng.standard_normal(v.size))
        elif k == 'p':
            xs.append(rng.standard_normal(2 * m * d))
        elif k == 'q':
            xs.append(rng.standard_normal(m * d))
    return np.concatenate(xs) if xs else np.zeros(0)


MODES = {
    'free': ['g', 'g', 'g', 'g'],
    'real': ['r', 'r', 'r', 'r'],
    'prodphi': ['p', 'p', 'g', 'g'],
    'rprodphi': ['q', 'q', 'r', 'r'],
    'prodall': ['p', 'p', 'p', 'p'],
    'shared': ['g', 'g', ('same', 0), 'g'],      # phi0 = chi0 (common vector, entangled)
    'rshared': ['r', 'r', ('same', 0), 'r'],
}


def structured_starts(m, d, real=False):
    S = L.structured(m, d)
    combos = [('Z', 'Z', 'W', 'W'), ('Z', 'W', 'Z', 'W'), ('Z', 'W', 'W', 'Z'), ('Z', 'G', 'Z', 'G'), ('Z', 'G-', 'G', 'Z'),
              ('G', 'G-', 'G', 'G-'), ('G', 'G-', 'G-', 'G'), ('W', 'Z', 'Z', 'W'), ('Z', 'W', 'G', 'G-'), ('Z', '1', 'Z', '1') if m >= 2 else ('Z', 'G', 'Z', 'G')]
    if m >= 2:
        combos += [('Z', 'D2', 'Z', 'D2'), ('B0', 'B1', 'B0', 'B1'), ('B0', 'B3', 'B3', 'B0'), ('Z', 'B0', 'B0', 'Z'),
                   ('B0', 'B0', 'B0', 'B0'), ('Z', '1', 'W', 'G'), ('Z', 'e1', 'Z', 'W'), ('e1', 'Z', 'Z', 'W'),
                   ('W', 'D2', 'W', 'D2'), ('Z', 'W', 'W', 'D2'), ('B0', 'B1', 'B1', 'B0'), ('G', 'B0', 'G', 'B0')]
    out = []
    for c in combos:
        out.append(('-'.join(c), [S[k] for k in c]))
    return out


def adv(stmt, m, d, t, mode, nrand=4, seed=0, maxiter=300, extra=(), verbose=False):
    rng = np.random.default_rng(seed)
    kinds = MODES[mode] if isinstance(mode, str) else mode
    npar = nparams(m, d, kinds)

    def fg(x):
        p = torch.tensor(x, requires_grad=True)
        vs = unpack(p, m, d, kinds)
        v = stmt(vs, m, d, t)
        (-v).backward()
        return -v.item(), np.nan_to_num(p.grad.numpy().copy())
    starts = []
    for i in range(nrand):
        starts.append(('rand%d' % i, rng.standard_normal(npar)))
    real = all(k in ('r', 'q', 'z') or isinstance(k, tuple) for k in kinds)
    for nm, vecs in list(structured_starts(m, d)) + list(extra):
        for s in range(2):
            starts.append((nm + '~%d' % s, pack(vecs, m, d, kinds, rng, 0.03 * (s + 1))))
    # near-product starts
    for i in range(nrand):
        e0 = np.zeros(d ** m); e0[0] = 1
        starts.append(('nz%d' % i, pack([e0] * 4, m, d, kinds, rng, [0.05, 0.2, 0.5, 1.0][i % 4])))
    best = (-1e9, None, None); res = []; t0 = time.time()
    for nm, x0 in starts:
        try:
            r = minimize(fg, x0, jac=True, method='L-BFGS-B', options={'maxiter': maxiter})
        except Exception as ex:
            if verbose: print('ERR', nm, ex)
            continue
        res.append((nm, -r.fun))
        if -r.fun > best[0]:
            best = (-r.fun, r.x, nm)
    top = sorted(res, key=lambda a: -a[1])[:3]
    vs = None
    if best[1] is not None:
        vs = [v.detach().numpy() for v in unpack(torch.tensor(best[1]), m, d, kinds)]
    return best[0], best[2], top, vs, time.time() - t0


# ------------------------------------------------------------------ statements
def q_of(vs, m, d, t):
    return L.extras(L.quantities(*vs, m, d, t), m, t)


def O1(vs, m, d, t):
    return L.quantities(*vs, m, d, t)['gap']


def Bprime(q, t, m):
    pc = q['pc']
    b = max(2 * t - 1, 0)
    w = torch.tensor([b ** k for k in pc]) if torch.is_tensor(q['piU']) else np.array([b ** k for k in pc])
    return (w * L.sqrtp(q['piU'], q['piV'])).sum()


def Pk(vs, m, d, t):
    q = L.quantities(*vs, m, d, t)
    return q['absZ'] - Bprime(q, t, m) - L.sqrtp(q['e00'], q['e11']) / t


def P1(vs, m, d, t):
    q = L.quantities(*vs, m, d, t)
    return q['absZ'] - Bprime(q, t, m) - L.sqrtp(q['e00'], q['e11'])


# ------------------------------------------------------------------ real-qubit decomposition statements
import rq as _rq

def _Ysplit(vs, m, d, t):
    q = L.quantities(*vs, m, d, t)
    Y = _rq.Y_all([vs[0].conj(), vs[1], vs[2], vs[3].conj()], m, t)
    pc = L.popcount(m)
    Yr = sum(t ** int(pc[C]) * Y[C] for C in range(1, 1 << m))
    return q, Y[0], Yr

def make_Y1(c):
    def f(vs, m, d, t):
        q, Y0, Yr = _Ysplit(vs, m, d, t)
        return Y0.abs() - Bprime(q, t, m) - c * L.sqrtp(q['e00'], q['e11'])
    return f

def make_Yr(c):
    def f(vs, m, d, t):
        q, Y0, Yr = _Ysplit(vs, m, d, t)
        return Yr.abs() - c * L.sqrtp(q['e00'], q['e11'])
    return f
