"""Core of the pure-state-decomposition (compressed two-replica) relaxation for real rank-two projectors
Pi = a a^T + b b^T on N qutrits.

For a Weyl operator E let M_E = X^dag E X (2x2, X = [a b]) and w_mu(E) = Tr(M_E sigma_mu)/2 (mu = 0,x,y,z), so that
<psi|E|psi> = w(E) . (1, r) for psi = X x with Bloch vector r of x x^dag.  Per weight class j put
    C_j = sum_{wt E = j} Re[w(E) w(E)^dag]          (real symmetric 4x4, the 'Gram tensor')
    T_j = sum_{wt E = j} M_E (x) M_E^dag = sum_{mu,nu} C_j[mu,nu] sigma_mu (x) sigma_nu   (4x4 operator).
Conventions of lpasy.py / NOTES.md Sec. 7: A_j = C_j[0,0], B_j = Tr C_j; pure-state enumerator A^r_j = (1,r)^T C_j (1,r).
"""
import itertools
from math import comb
import numpy as np

s0 = np.eye(2, dtype=complex)
sx = np.array([[0, 1], [1, 0]], dtype=complex)
sy = np.array([[0, -1j], [1j, 0]])
sz = np.array([[1, 0], [0, -1]], dtype=complex)
SIG = [s0, sx, sy, sz]
SWAP2 = np.zeros((4, 4)); 
for i in range(2):
    for j in range(2):
        SWAP2[2 * i + j, 2 * j + i] = 1


def kraw(N, p, q, r, s):
    """(M A)_m = coeff of x^{N-m} y^m in sum_j A_j (p x + q y)^{N-j} (r x + s y)^j (same as lpasy.kraw)."""
    M = [[0] * (N + 1) for _ in range(N + 1)]
    for j in range(N + 1):
        for h in range(N - j + 1):
            c1 = comb(N - j, h) * p ** (N - j - h) * q ** h
            for g in range(j + 1):
                M[h + g][j] += c1 * comb(j, g) * r ** (j - g) * s ** g
    return M


def T_of_C(C):
    return sum(C[m][n] * np.kron(SIG[m], SIG[n]) for m in range(4) for n in range(4))


def weyl1():
    w = np.exp(2j * np.pi / 3)
    X = np.roll(np.eye(3), 1, axis=0)
    Z = np.diag([1, w, w * w])
    return [np.linalg.matrix_power(X, p) @ np.linalg.matrix_power(Z, q) for p in range(3) for q in range(3)]


def brute_C(a, b, N):
    """C_j by brute force over all 9^N Weyl operators (small N only)."""
    W = weyl1()
    Xm = np.stack([a, b], axis=1).astype(complex)
    C = [np.zeros((4, 4)) for _ in range(N + 1)]
    for lab in itertools.product(range(9), repeat=N):
        # apply E to X column-wise without forming 3^N x 3^N
        Y = Xm.reshape([3] * N + [2])
        for site, l in enumerate(lab):
            Y = np.tensordot(W[l], Y, axes=([1], [site]))
            Y = np.moveaxis(Y, 0, site)
        M = Xm.conj().T @ Y.reshape(-1, 2)
        w = np.array([np.trace(M @ s) / 2 for s in SIG])
        C[sum(1 for l in lab if l)] += np.real(np.outer(w, w.conj()))
    return C
