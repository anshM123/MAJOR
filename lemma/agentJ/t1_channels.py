"""Check Q = q(x^y)/4 and the real-skew channel split at the appended site:
q_{n+1}(J) = sum_ab q_n(S0_ab) + sum_ab q_n(A_ab) - (1/6) q_n(T)."""
import numpy as np
from jlib import *
rng = np.random.default_rng(1)
def orthonorm(x, y):
    x = x / np.linalg.norm(x); y = y - np.sum(x * y) * x; y /= np.linalg.norm(y); return x, y
for N in [2, 3, 4]:
    x, y = orthonorm(randn(N, rng), randn(N, rng))
    z = (x + 1j * y) / np.sqrt(2)
    J = wedge(x, y, N)
    print(N, Qdef(z.ravel(), N), qform(J, N) / 4)
    n = N - 1
    # J tensor axes: rows 0..N-1, cols N..2N-1 ; new site = N-1 (row) and 2N-1 (col)
    Jab = np.moveaxis(J, [N - 1, 2 * N - 1], [0, 1])  # shape 3,3, rows(n), cols(n)
    T = np.einsum('aa...->...', Jab)
    S = (Jab + np.swapaxes(Jab, 0, 1)) / 2
    A = (Jab - np.swapaxes(Jab, 0, 1)) / 2
    S0 = S - np.einsum('ab,...->ab...', np.eye(3), T) / 3
    c2 = sum(qform(S0[a, b], n) for a in range(3) for b in range(3))
    c1 = sum(qform(A[a, b], n) for a in range(3) for b in range(3))
    c0 = qform(T, n)
    print('   split', c2 + c1 - c0 / 6, ' c2,c1,c0 =', c2, c1, c0)
