"""Physical sector data (A_k, Cq_k) of an actual rank-2 C = X Y^dag, by brute force."""
import numpy as np, itertools

def sector_proj(n):
    # per site operator-space projector onto trace direction: vec(I)/sqrt3
    w = np.eye(3).ravel() / np.sqrt(3)
    Pi = np.outer(w, w); Qo = np.eye(9) - Pi
    return Pi, Qo

def data(X, Y):
    """X, Y: 3^n x 2 isometries. returns A_k, Cq_k."""
    n = int(round(np.log(X.shape[0]) / np.log(3)))
    Pi, Qo = sector_proj(n)
    dy = {}
    for a in range(2):
        for b in range(2):
            Dm = np.outer(X[:, a], Y[:, b].conj())  # x_a y_b^dag
            # reshape to (i1..in, j1..jn) -> site-paired (i1 j1, ..., in jn)
            T = Dm.reshape((3,) * (2 * n))
            perm = [x for i in range(n) for x in (i, n + i)]
            dy[(a, b)] = T.transpose(perm).reshape((9,) * n)
    A = np.zeros(n + 1); Cq = np.zeros(n + 1)
    for T in itertools.product([0, 1], repeat=n):
        vecs = {}
        for key, t in dy.items():
            v = t
            for i in range(n):
                op = Pi if T[i] else Qo
                v = np.moveaxis(np.tensordot(op, v, axes=([1], [i])), 0, i)
            vecs[key] = v.ravel()
        keys = [(0, 0), (0, 1), (1, 0), (1, 1)]
        N = np.array([[np.vdot(vecs[k1], vecs[k2]) for k2 in keys] for k1 in keys])
        phi = np.array([1, 0, 0, 1]) / np.sqrt(2)
        a = np.real(phi @ N @ phi)
        k = sum(T)
        A[k] += a
        Cq[k] += np.real(np.trace(N)) - a
    return A, Cq

def rand_iso(n, rng, real=False):
    Z = rng.normal(size=(3 ** n, 2)) + (0 if real else 1j * rng.normal(size=(3 ** n, 2)))
    Q, _ = np.linalg.qr(Z)
    return Q
