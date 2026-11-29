"""Numerical check of the reformulations in D.md, section 1."""
import numpy as np, itertools
from lib import *

rng = np.random.default_rng(1)
X1 = 2 * F9 - I9
Y1 = 2 * D9 - I9
Mmat = np.array([[1/3, 1/3, 1/3], [1, .5, -.5], [5/3, -5/6, 1/6]])
Nmat = np.array([[1/3, -1/3, 1/3], [1, -.5, -.5], [5/3, 5/6, 1/6]])

def kronpow(M, n):
    out = np.array([[1.0]])
    for _ in range(n):
        out = np.kron(out, M)
    return out

for n in [1, 2, 3]:
    for trial in range(3):
        z = rand_z(n, rng)
        z = z / np.linalg.norm(z)
        Q = Q_def(z, n)
        SA, SB = SA_SB(z, n)
        T = (two_rep_expect(z, z, [X1] * n, n) - two_rep_expect(z, z, [Y1] * n, n)).real / 2 ** (n + 1)
        p = sector_purities(z, n)
        Qp = sum((-0.5) ** r.count(0) * p[r] for r in p if r.count(1) % 2 == 1)
        pv = np.array([p[r] for r in itertools.product(range(3), repeat=n)])
        ev = np.array([two_rep_expect(z, z, [[E0, E1, E2][j] for j in r], n).real
                       for r in itertools.product(range(3), repeat=n)])
        err_mw = np.abs(kronpow(Mmat, n) @ pv - pv).max()
        err_e = np.abs(kronpow(Nmat, n) @ pv - ev).max()
        print(n, 'Q', round(Q, 6), '|Q-(SA-SB)/2|', abs(Q - (SA - SB) / 2), '|Q-T|', abs(Q - T),
              '|Q-sector|', abs(Q - Qp), 'MacW', err_mw, 'e=N p', err_e)

# product identity Q-(x(x)y) = Q-_x Q+_y + Q+_x Q-_y, Q+- = (SA +- SB)/2
for (n1, n2) in [(1, 1), (1, 2), (2, 1)]:
    x = rand_z(n1, rng); y = rand_z(n2, rng)
    a1, b1 = SA_SB(x, n1); a2, b2 = SA_SB(y, n2)
    a, b = SA_SB(np.kron(x, y), n1 + n2)
    Qm = lambda a, b: (a - b) / 2
    Qp = lambda a, b: (a + b) / 2
    print('product', n1, n2, abs(Qm(a, b) - (Qm(a1, b1) * Qp(a2, b2) + Qp(a1, b1) * Qm(a2, b2))),
          abs(Qp(a, b) - (Qp(a1, b1) * Qp(a2, b2) + Qm(a1, b1) * Qm(a2, b2))))
