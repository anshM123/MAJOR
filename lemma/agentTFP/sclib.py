"""Single-click EP numerics.  C = X Y^dag on (C^d)^n, rank<=r.
Sectors: E_j(C) = (Tr_j C) (x) I_j / d.  Pi_k = click-number-k projector (commuting E_j)."""
import numpy as np
from scipy.optimize import minimize

def E(T, j, n, d):
    # T has shape (d,)*2n ; row index j, column index j+n
    tr = np.trace(T, axis1=j, axis2=j + n) / d          # removes axes j, j+n
    out = np.expand_dims(np.expand_dims(tr, j), j + n)  # re-insert
    eye = np.eye(d).reshape([d if a in (j, j + n) else 1 for a in range(2 * n)])
    return out * eye

def sectors(C, n, d, kmax=2):
    """returns list comps[0..kmax] with comps[kmax] = all sectors with >= kmax clicks"""
    T = C.reshape([d] * (2 * n))
    comps = [T] + [np.zeros_like(T) for _ in range(kmax)]
    for j in range(n):
        new = [np.zeros_like(T) for _ in range(kmax + 1)]
        for k, Z in enumerate(comps):
            if not np.any(Z):
                continue
            EZ = E(Z, j, n, d)
            new[k] += Z - EZ
            new[min(k + 1, kmax)] += EZ
        comps = new
    D = d ** n
    return [c.reshape(D, D) for c in comps]

def unpack(z, n, d, r, cplx=True):
    D = d ** n
    m = D * r
    if cplx:
        X = (z[:m] + 1j * z[m:2 * m]).reshape(D, r)
        Y = (z[2 * m:3 * m] + 1j * z[3 * m:4 * m]).reshape(D, r)
    else:
        X = z[:m].reshape(D, r); Y = z[m:2 * m].reshape(D, r)
    return X, Y

def obj(z, n, d, r, lam, cplx=True):
    """-(P1 - lam*P>=2) and gradient"""
    X, Y = unpack(z, n, d, r, cplx)
    C = X @ Y.conj().T
    comps = sectors(C, n, d, 2)
    N = np.vdot(C, C).real
    G = comps[1] - lam * comps[2]          # self-adjoint superop applied to C
    F = np.vdot(C, G).real
    f = F / N
    # d f / d conj(C) = (G - f C)/N  ; C = X Y^dag
    W = (G - f * C) / N
    gX = W @ Y            # dF/dconj(X)
    gY = W.conj().T @ X   # dF/dconj(Y)
    if cplx:
        g = np.concatenate([2 * gX.real.ravel(), 2 * gX.imag.ravel(), 2 * gY.real.ravel(), 2 * gY.imag.ravel()])
    else:
        g = np.concatenate([2 * gX.real.ravel(), 2 * gY.real.ravel()])
    return -f, -g

def stats(C, n, d):
    comps = sectors(C, n, d, n if n > 0 else 1)
    N = np.vdot(C, C).real
    return [np.vdot(c, c).real / N for c in comps]

def maximise(n, d, r=2, lam=50.0, starts=10, seed=0, cplx=True, maxiter=3000):
    rng = np.random.default_rng(seed)
    D = d ** n
    best = None
    for s in range(starts):
        z0 = rng.standard_normal((4 if cplx else 2) * D * r)
        res = None
        for L in ([0.0, lam / 10, lam, 10 * lam] if lam > 0 else [0.0]):
            res = minimize(obj, z0 if res is None else res.x, args=(n, d, r, L, cplx), jac=True,
                           method='L-BFGS-B', options={'maxiter': maxiter, 'gtol': 1e-12, 'ftol': 1e-15})
        X, Y = unpack(res.x, n, d, r, cplx)
        C = X @ Y.conj().T
        st = stats(C, n, d)
        if best is None or -res.fun > best[0]:
            best = (-res.fun, st, C)
    return best
