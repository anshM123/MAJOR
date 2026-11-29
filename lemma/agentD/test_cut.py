import numpy as np, itertools
from scipy.stats import ortho_group
from lib import *
from merge_lp import *
rng = np.random.default_rng(5)
n = 4
z = isotropize(rand_z(n, rng))
params = rng.standard_normal(18 * (n - 2) + 54)
k = n - 2
Gs = [params[18*s:18*s+9] + 1j*params[18*s+9:18*s+18] for s in range(k)]
Gs = [g.reshape(3, 3) / np.linalg.norm(g) for g in Gs]
v = params[18*k:18*k+27] + 1j*params[18*k+27:18*k+54]; V = v.reshape(3, 9) / np.linalg.norm(v)
W = np.kron(np.kron(Gs[0], Gs[1]), V)
e = {tau: two_rep_expect(z, z, [Es[j] for j in tau], n).real for tau in itertools.product(range(3), repeat=n)}
for sign in [-1, 1]:
    c = cut_coeffs(params, n, sign)
    twirled = sum(c[t] * e[t] for t in c)
    vals = []
    for _ in range(4000):
        O = [ortho_group.rvs(3, random_state=rng) for _ in range(n)]
        Oz = np.kron(np.kron(np.kron(O[0], O[1]), O[2]), O[3]) @ z
        y = W @ Oz
        SA, SB = SA_SB(y, 3)
        vals.append((SA + sign * SB) / 2)
    print(sign, 'twirled formula', twirled, 'MC average', np.mean(vals), '+-', np.std(vals) / np.sqrt(len(vals)), 'min sample', min(vals))
