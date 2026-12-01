"""Core utilities for agent TUBE.

Conventions
-----------
Sites are qutrits, n sites, D = 3^n.  Basis index of |x_1 ... x_n> is the usual
row-major integer (site 1 most significant).  For an operator C (D x D):

    q(C) = sum_J (-s)^{|J|} ||Tr_J C||_F^2 = <C, W^{(x)n} C>,  W(X) = X - s Tr(X) I  per site,

s = 2/5, r = 3/5, mu_n = (1/3) r^n.  R(C) = q(C)/||C||^2.

Equality point C0 = (P/sqrt2) (x) |0><0|^{(x)(n-1)},  P = |0><0| + |1><1|.
S = span{|0,0..0>, |1,0..0>} = support of C0.
"""
import numpy as np

s = 2.0 / 5.0
r = 3.0 / 5.0


def mu(n):
    return (1.0 / 3.0) * r ** n


def apply_W(C, n, d=3):
    """Return W^{(x)n} C for C of shape (d^n, d^n)."""
    Dm = d ** n
    X = C.reshape((d,) * n + (d,) * n)
    for j in range(n):
        # trace over (row_j, col_j)
        tr = np.trace(X, axis1=j, axis2=n + j)  # shape: other 2n-2 axes
        # X - s * delta_{row_j col_j} * tr
        tr_exp = np.expand_dims(np.expand_dims(tr, j), n + j)  # broadcast
        eye_shape = [1] * (2 * n)
        eye_shape[j] = d
        eye_shape[n + j] = d
        X = X - s * tr_exp * np.eye(d).reshape(eye_shape)
    return X.reshape(Dm, Dm)


def q(C, n, d=3):
    return float(np.real(np.vdot(C, apply_W(C, n, d))))


def R(C, n, d=3):
    return q(C, n, d) / float(np.real(np.vdot(C, C)))


def idx(digits, d=3):
    v = 0
    for x in digits:
        v = v * d + x
    return v


def digits_of(i, n, d=3):
    out = []
    for _ in range(n):
        out.append(i % d)
        i //= d
    return out[::-1]


def C0(n):
    D = 3 ** n
    C = np.zeros((D, D), complex)
    for x in (0, 1):
        i = idx([x] + [0] * (n - 1))
        C[i, i] = 1 / np.sqrt(2)
    return C


def S_indices(n):
    return [idx([0] + [0] * (n - 1)), idx([1] + [0] * (n - 1))]


def perp_indices(n):
    S = set(S_indices(n))
    return [i for i in range(3 ** n) if i not in S]


def tangent_basis(n):
    """REAL basis (list of D x D complex matrices; the tangent space is their REAL span)
    of the tangent space of the equality cone M_n = {c P' (x) a a^dagger} at C0.
    Real dim = 4n + 2: C0, iC0; Hermitian P-rotations |2><v|+|v><2| (v = e0, ie0, e1, ie1);
    Hermitian spectator rotations P/sqrt2 (x) (|w><0|+|0><w|)_j (w = e1, ie1, e2, ie2)."""
    D = 3 ** n
    T = [C0(n), 1j * C0(n)]
    vac = [0] * (n - 1)
    for v in (0, 1):
        for ph in (1.0, 1j):
            M = np.zeros((D, D), complex)
            # |2><ph v| + |ph v><2|
            M[idx([2] + vac), idx([v] + vac)] = np.conj(ph)
            M[idx([v] + vac), idx([2] + vac)] = ph
            T.append(M)
    for j in range(1, n):
        for w in (1, 2):
            for ph in (1.0, 1j):
                M = np.zeros((D, D), complex)
                for x in (0, 1):
                    dg = [x] + vac
                    dw = list(dg)
                    dw[j] = w
                    M[idx(dw), idx(dg)] += ph / np.sqrt(2)
                    M[idx(dg), idx(dw)] += np.conj(ph) / np.sqrt(2)
                T.append(M)
    return T


def orthonormal_complex(mats):
    """Gram-Schmidt on complex matrices (complex inner product)."""
    out = []
    for M in mats:
        V = M.astype(complex).copy()
        for Q in out:
            V = V - np.vdot(Q, V) * Q
        nr = np.linalg.norm(V)
        if nr > 1e-12:
            out.append(V / nr)
    return out


def G_diag(n):
    """K C0 = W C0 - mu C0 is diagonal, supported on S^perp x S^perp."""
    D = 3 ** n
    C = C0(n)
    Gm = apply_W(C, n) - mu(n) * C
    return Gm


def chart_poly(A, B, E, n, t=1.0):
    """Exact polynomial rank-2 chart:
         C = [[I/sqrt2 + tA, tB], [tE/sqrt2 + t^2 E A, t^2 E B]]
    in the block order (S, S^perp).  A: 2x2, B: 2 x (D-2), E: (D-2) x 2.
    C = U V^dagger with U = [I; tE], V^dagger = [I/sqrt2 + tA, tB]."""
    D = 3 ** n
    S = S_indices(n)
    Pp = perp_indices(n)
    U = np.zeros((D, 2), complex)
    U[S, :] = np.eye(2)
    U[Pp, :] = t * E
    Vd = np.zeros((2, D), complex)
    Vd[:, S] = np.eye(2) / np.sqrt(2) + t * A
    Vd[:, Pp] = t * B
    return U @ Vd


def chart_schur(A, B, Dm, n, t=1.0):
    """The brief's rank-2 chart C = [[I/sqrt2 + tA, tB],[tD, t^2 D (I/sqrt2+tA)^{-1} B]]."""
    D = 3 ** n
    S = S_indices(n)
    Pp = perp_indices(n)
    M = np.eye(2) / np.sqrt(2) + t * A
    C = np.zeros((D, D), complex)
    C[np.ix_(S, S)] = M
    C[np.ix_(S, Pp)] = t * B
    C[np.ix_(Pp, S)] = t * Dm
    C[np.ix_(Pp, Pp)] = t * t * Dm @ np.linalg.solve(M, B)
    return C
