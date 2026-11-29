"""Check the explicit two-replica certificates (isotropic unit z):
 n = 2 :  Q = 3/4 (e_02 + e_20) + e_11
 n = 3 :  Q = 1/2 sum_{perm(1,1,2)} e + 1/2 sum_{perm(0,1,1)} e + 9/8 sum_{perm(0,0,2)} e + p_111
with e_tau = <z z|E_tau|z z>, p_rho = ||Pi_rho(|z><z|)||^2 (all >= 0)."""
import numpy as np, itertools
from lib import *
Es = [E0, E1, E2]
rng = np.random.default_rng(7)
def e_of(z, n):
    return {t: two_rep_expect(z, z, [Es[j] for j in t], n).real for t in itertools.product(range(3), repeat=n)}
def perms(c):
    return set(itertools.permutations(c))
for trial in range(4):
    z = isotropize(rand_z(2, rng)); e = e_of(z, 2)
    print('n=2', Q_def(z, 2), 0.75 * (e[(0, 2)] + e[(2, 0)]) + e[(1, 1)])
for trial in range(4):
    z = isotropize(rand_z(3, rng)); e = e_of(z, 3); p = sector_purities(z, 3)
    rhs = 0.5 * sum(e[t] for t in perms((1, 1, 2))) + 0.5 * sum(e[t] for t in perms((0, 1, 1))) \
        + 9 / 8 * sum(e[t] for t in perms((0, 0, 2))) + p[(1, 1, 1)]
    print('n=3', Q_def(z, 3), rhs)
# general (non-isotropic) z: the identities pick up a multiple of |z^T z|^2
for n in [2, 3]:
    z = rand_z(n, rng); z /= np.linalg.norm(z); e = e_of(z, n)
    if n == 2:
        rhs = 0.75 * (e[(0, 2)] + e[(2, 0)]) + e[(1, 1)]
    else:
        p = sector_purities(z, 3)
        rhs = 0.5 * sum(e[t] for t in perms((1, 1, 2))) + 0.5 * sum(e[t] for t in perms((0, 1, 1))) \
            + 9 / 8 * sum(e[t] for t in perms((0, 0, 2))) + p[(1, 1, 1)]
    print('general z, n=%d: (Q - rhs)/|z^Tz|^2 =' % n, (Q_def(z, n) - rhs) / abs(z @ z) ** 2)
