"""Core objects for the zeros route (agent C).

C is an operator on (C^3)^{(x) n}, stored as a 3^n x 3^n complex matrix.
Phi_{n,t} = (id - t Tr(.) I)^{(x) n}.
"""
import numpy as np
import itertools

d = 3


def ptrace_keep(C, n, keep):
    """partial trace over copies not in `keep` (keep sorted list); returns matrix on keep."""
    T = C.reshape([d] * (2 * n))
    tr = [i for i in range(n) if i not in keep]
    # trace out copies one by one from the highest index
    cur_n = n
    idx = list(range(n))
    for i in sorted(tr, reverse=True):
        pos = idx.index(i)
        T = np.trace(T, axis1=pos, axis2=cur_n + pos)
        idx.pop(pos)
        cur_n -= 1
    D = d ** cur_n
    return T.reshape(D, D)


def phi1(X, t):
    return X - t * np.trace(X) * np.eye(X.shape[0])


def apply_site(op, Y, n, i):
    D = d ** n
    Yt = Y.reshape([d] * n + [d] * n)
    Yt = np.moveaxis(Yt, [i, n + i], [0, 1])
    sh = Yt.shape
    Z = Yt.reshape(d, d, -1)
    # op linear: X -> X - t Tr X I
    out = op(Z)
    out = out.reshape(sh)
    out = np.moveaxis(out, [0, 1], [i, n + i])
    return out.reshape(D, D)


def Phi(C, n, t):
    def op(Z):
        tr = np.einsum('aak->k', Z)
        out = Z.copy()
        for a in range(d):
            out[a, a, :] -= t * tr
        return out
    Y = C
    for i in range(n):
        Y = apply_site(op, Y, n, i)
    return Y


def q(C, n, t):
    return np.real(np.vdot(C, Phi(C, n, t)))


def marg_ranks(U, n, tol=1e-6):
    """eigenvalues of one-copy marginals of projector onto range of isometry U."""
    P = U @ U.conj().T
    out = []
    for i in range(n):
        m = ptrace_keep(P, n, [i])
        out.append(np.linalg.eigvalsh(m))
    return out


def thickness(C, n):
    U, s, Vh = np.linalg.svd(C)
    U = U[:, :2]; V = Vh[:2].conj().T
    eu = marg_ranks(U, n); ev = marg_ranks(V, n)
    return min(min(e[0] for e in eu), min(e[0] for e in ev)), eu, ev
