"""Basic objects for the real Werner endpoint, sector/irrep form.

Superoperators act on vec(X) with X a 3^n x 3^n matrix.  We work with the
"Choi-type" tensor T[a,b,c,d] = (P(e_a e_c^T))_{b d}, so that
    v^T P(u u^T) v = sum u_a u_c v_b v_d T[a,b,c,d].
"""
import numpy as np
import itertools

d = 3


def phi1(X):
    return np.trace(X) * np.eye(X.shape[0]) - X / 2


def psi1(X):
    return X - X.T / 2


def apply_site(op, Y, n, i):
    """apply a one-site linear map op (on 3x3) at site i of a 3^n x 3^n matrix"""
    D = d ** n
    Yt = Y.reshape([d] * n + [d] * n)
    # move row index i and col index i to the front
    Yt = np.moveaxis(Yt, [i, n + i], [0, 1])
    sh = Yt.shape
    Z = Yt.reshape(d, d, -1)
    out = np.empty_like(Z)
    for k in range(Z.shape[2]):
        out[:, :, k] = op(Z[:, :, k])
    out = out.reshape(sh)
    out = np.moveaxis(out, [0, 1], [i, n + i])
    return out.reshape(D, D)


def apply_tensor(ops, Y):
    n = len(ops)
    for i, op in enumerate(ops):
        Y = apply_site(op, Y, n, i)
    return Y


def Pmap(Y, n, sign):
    return apply_tensor([phi1] * n, Y) + sign * apply_tensor([psi1] * n, Y)


def f_direct(u, v, n, sign):
    Y = np.outer(u, u)
    return v @ Pmap(Y, n, sign) @ v


# ---- irrep (j=0,1,2) form on R^3 (x) R^3 (row (x) col) per site -------------
I9 = np.eye(9)
F9 = np.zeros((9, 9))
for a in range(3):
    for b in range(3):
        F9[3 * b + a, 3 * a + b] = 1
Om = np.zeros(9)
for a in range(3):
    Om[3 * a + a] = 1
O9 = np.outer(Om, Om)
E0 = O9 / 3
E1 = (I9 - F9) / 2
E2 = (I9 + F9) / 2 - O9 / 3
Es = [E0, E1, E2]
phis = [2.5, -0.5, -0.5]
psis = [0.5, 1.5, 0.5]


def coef(tau, sign):
    a = tau.count(0); b = tau.count(1); c = tau.count(2)
    return 2.0 ** (-len(tau)) * (5 ** a * (-1) ** (b + c) + sign * 3 ** b)


def rand_unit(N, rng):
    x = rng.standard_normal(N)
    return x / np.linalg.norm(x)
