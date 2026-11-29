"""Agent E library: O(3)-covariant maps a*D + b*id + c*T on qutrit copies, tensor products,
alternating minimisation of least output eigenvalues.

A 'copy map' is either a tuple (a, b, c) meaning a*D + b*id + c*T on C^3 (D(X)=Tr(X) I),
or ('anc', k) meaning id on an ancilla of dimension k.
"""
import numpy as np

# basic maps
D = (1.0, 0.0, 0.0)
ID = (0.0, 1.0, 0.0)
T = (0.0, 0.0, 1.0)


def lin(*pairs):
    a = b = c = 0.0
    for w, m in pairs:
        a += w * m[0]; b += w * m[1]; c += w * m[2]
    return (a, b, c)


def comp_T(m):
    """T o m  (T o (aD + b id + c T) = aD + c id + b T)"""
    return (m[0], m[2], m[1])


F = (5 / 12, -1 / 12, -2 / 12)
TF = comp_T(F)
E = (3 / 12, -1 / 12, 0.0)          # (3D - id)/12, entanglement breaking
Q = (1 / 6, 0.0, -1 / 6)            # (D - T)/6 = W/3
W = (0.5, 0.0, -0.5)                # (D - T)/2, Choi = P_anti
TW = comp_T(W)                      # (D - id)/2 reduction
G = (3 / 12, -1 / 12, -2 / 12)      # F - D/6
TG = comp_T(G)


def dims(maps):
    return [3 if not (isinstance(m, tuple) and len(m) == 2 and m[0] == 'anc') else m[1] for m in maps]


def apply(maps, X):
    """Apply tensor product of copy maps to matrix X (dim N x N)."""
    ds = dims(maps)
    n = len(ds)
    Xt = X.reshape(ds + ds)
    for s, m in enumerate(maps):
        if isinstance(m, tuple) and len(m) == 2 and m[0] == 'anc':
            continue
        a, b, c = m
        out = 0
        if b != 0:
            out = out + b * Xt
        if c != 0:
            out = out + c * np.swapaxes(Xt, s, n + s)
        if a != 0:
            tr = np.trace(Xt, axis1=s, axis2=n + s)  # removes axes s, n+s
            # re-insert identity on copy s
            tr = np.expand_dims(tr, axis=s)          # row axis s
            tr = np.expand_dims(tr, axis=n + s)      # col axis n+s
            eye_shape = [1] * (2 * n)
            eye_shape[s] = 3; eye_shape[n + s] = 3
            out = out + a * tr * np.eye(3).reshape(eye_shape)
        Xt = out
    N = int(np.prod(ds))
    return Xt.reshape(N, N)


def lmin(M):
    M = (M + M.conj().T) / 2
    w, V = np.linalg.eigh(M)
    return w[0], V[:, 0]


def altmin(maps, rng, starts=20, iters=300, real=False, x0=None, tol=1e-13):
    """min over unit x,y of <y|Phi(xx*)|y>, Phi self-adjoint (all copy maps are)."""
    N = int(np.prod(dims(maps)))
    best = (np.inf, None, None)
    for st in range(starts):
        if x0 is not None and st == 0:
            x = x0.copy()
        else:
            x = rng.standard_normal(N) + (0 if real else 1j * rng.standard_normal(N))
        x = x / np.linalg.norm(x)
        val_old = np.inf
        for it in range(iters):
            v, y = lmin(apply(maps, np.outer(x, x.conj())))
            v2, x = lmin(apply(maps, np.outer(y, y.conj())))
            if real:
                x = x.real if np.linalg.norm(x.real) > 1e-8 else x.imag
                x = x / np.linalg.norm(x)
            if abs(val_old - v2) < tol:
                break
            val_old = v2
        if v2 < best[0]:
            best = (v2, x, y)
    return best


def kron_all(vs):
    out = np.array([1.0 + 0j])
    for v in vs:
        out = np.kron(out, v)
    return out
