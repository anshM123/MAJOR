"""check 2^{n+2} Q_{n+1}(z) = <xi0|3A- - 2A+|xi0> - <xi1|2A- + A+|xi1> + <xi2|A+|xi2>,  xi_j = (I (x) E_j)|zz>"""
import numpy as np, sys, itertools
sys.path.insert(0, '/home/user/MAJOR/lemma/agentD')
from lib import rand_z, Q_def
d = 3
I9 = np.eye(9); F = np.zeros((9, 9))
for a in range(3):
    for b in range(3):
        F[a * 3 + b, b * 3 + a] = 1
Om = np.eye(3).ravel(); D = np.outer(Om, Om)
E0 = D / 3; E1 = (I9 - F) / 2; E2 = (I9 + F) / 2 - E0
X = 2 * F - I9; Y = 2 * D - I9
rng = np.random.default_rng(0)
for n in [1, 2, 3]:
    z = rand_z(n + 1, rng); z /= np.linalg.norm(z)
    T = z.reshape([3] * (n + 1))
    # |zz> arranged as pairs per site: index (s1 r1, s1 r2, s2 r1, s2 r2, ...)
    zz = np.einsum(T, list(range(0, 2 * (n + 1), 2)), T, list(range(1, 2 * (n + 1), 2))).ravel()
    def op(Ms):
        out = np.ones((1, 1))
        for M in Ms:
            out = np.kron(out, M)
        return out
    Am = op([X] * n) - op([Y] * n); Ap = op([X] * n) + op([Y] * n)
    xi = [op([np.eye(9 ** n), E]) @ zz for E in (E0, E1, E2)]
    xi = [np.kron(np.eye(9 ** n), E) @ zz for E in (E0, E1, E2)]
    rhs = (xi[0].conj() @ (3 * np.kron(Am, I9) - 2 * np.kron(Ap, I9)) @ xi[0]
           - xi[1].conj() @ (2 * np.kron(Am, I9) + np.kron(Ap, I9)) @ xi[1]
           + xi[2].conj() @ np.kron(Ap, I9) @ xi[2])
    print(n + 1, 'lhs', 2 ** (n + 2) * Q_def(z, n + 1), 'rhs', rhs.real)
