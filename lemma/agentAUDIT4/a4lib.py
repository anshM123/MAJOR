"""agentAUDIT4 independent library (written from the definitions; imports nothing from other agents).
Two-copy tensors on m sites of dim d: array of shape (d,)*m (copy 1) + (d,)*m (copy 2).
"""
import numpy as np, itertools
rng = np.random.default_rng(12345)

def randvec(n, rng=rng, real=False):
    v = rng.normal(size=n) + (0 if real else 1j*rng.normal(size=n))
    return v/np.linalg.norm(v)

def nrm(v): return v/np.linalg.norm(v)

def kron(*vs):
    out = np.array([1.0+0j])
    for v in vs: out = np.kron(out, v)
    return out

def pair(x, y, m, d):
    return np.multiply.outer(x.reshape((d,)*m), y.reshape((d,)*m))

def swap_site(T, j, m):
    """apply F_j: exchange axis j (copy1) with axis m+j (copy2)"""
    return np.swapaxes(T, j, m+j)

def apply_ops(T, ops, m):
    """ops: list of length m, each a function T->T acting on site j (sequential, commuting)"""
    for j, f in enumerate(ops):
        if f is not None: T = f(T, j)
    return T

def Ps(T, j, m): return 0.5*(T + swap_site(T, j, m))
def Pa(T, j, m): return 0.5*(T - swap_site(T, j, m))

def PiE(T, E, m):
    for j in range(m):
        T = Pa(T, j, m) if j in E else Ps(T, j, m)
    return T

def Gop(T, t, m):
    for j in range(m):
        T = (1+t)*T - t*swap_site(T, j, m)
    return T

def ip(A, B): return np.vdot(A.ravel(), B.ravel())

def subsets(m):
    for k in range(m+1):
        for E in itertools.combinations(range(m), k):
            yield frozenset(E)

def law(x, y, m, d):
    T = pair(x, y, m, d)
    return {E: ip(T, PiE(T, E, m)).real for E in subsets(m)}

def energy(x, y, t, m, d):
    T = pair(x, y, m, d)
    return (ip(T, Gop(T, t, m)) - ip(T, T)).real

def beta(t): return max(2*t-1, 0.0)

def wE(k, t): return t**k if k % 2 == 0 else t**(k-1)

def quad(phi0, phi1, chi0, chi1, t, m, d):
    """returns dict with Z, e00, e11, e01, e10, B, Bp"""
    p = pair(phi0, chi1, m, d); q = pair(phi1, chi0, m, d)
    Z = ip(p, Gop(q, t, m))
    e00 = energy(phi0, chi0, t, m, d); e11 = energy(phi1, chi1, t, m, d)
    piU = law(phi0, phi1, m, d); piV = law(chi0, chi1, m, d)
    b = beta(t)
    B = sum(wE(len(E), t)*np.sqrt(max(piU[E], 0)*max(piV[E], 0)) for E in piU)
    Bp = sum((b**len(E) if len(E) > 0 else 1.0)*np.sqrt(max(piU[E], 0)*max(piV[E], 0)) for E in piU)
    return dict(Z=Z, e00=e00, e11=e11, B=B, Bp=Bp, piU=piU, piV=piV)

def gaps(phi0, phi1, chi0, chi1, t, m, d):
    Q = quad(phi0, phi1, chi0, chi1, t, m, d)
    s = np.sqrt(max(Q['e00'], 0)*max(Q['e11'], 0)); az = abs(Q['Z'])
    return dict(O1=t*az - t*Q['B'] - s, Pk=az - Q['Bp'] - s/t, P1=az - Q['Bp'] - s, **Q)

def prod_state(vs): return kron(*vs)

def params_to_vec(x, n):
    v = x[:n] + 1j*x[n:2*n]
    nv = np.linalg.norm(v)
    return v/nv if nv > 0 else v

from scipy.optimize import minimize as _minimize
def adv(gapfun, npar, starts=8, rng=rng, x0s=None, maxiter=300, scale=1.0):
    """maximise gapfun(x) by L-BFGS from random starts; returns (best, xbest)"""
    best = -np.inf; xb = None
    inits = list(x0s or []) + [scale*rng.normal(size=npar) for _ in range(starts)]
    for x0 in inits:
        try:
            r = _minimize(lambda x: -gapfun(x), x0, method='L-BFGS-B', options=dict(maxiter=maxiter))
            if -r.fun > best: best, xb = -r.fun, r.x
        except Exception as ex:
            print("opt error", ex)
    return best, xb

def vecs_from(x, sizes):
    out = []; i = 0
    for n in sizes:
        out.append(params_to_vec(x[i:i+2*n], n)); i += 2*n
    return out
