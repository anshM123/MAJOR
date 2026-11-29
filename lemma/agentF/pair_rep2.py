"""Two-replica LP (agent D's sector LP) for Q^+ = sum_{#1 even} (-1/2)^{#0} p_rho on isotropic z, n = 1..6.
(Sanity: identity Q^+ = that sum is checked on random isotropic z first.)"""
import numpy as np, sys, itertools
sys.path.insert(0, '/home/user/MAJOR/lemma/agentD')
from lib import rand_z, isotropize, sector_purities, SA_SB
from sector_lp import build, comps, mult
from scipy.optimize import linprog
rng = np.random.default_rng(1)
for n in [2, 3]:
    z = isotropize(rand_z(n, rng)); p = sector_purities(z, n); SA, SB = SA_SB(z, n)
    qp = sum((-0.5) ** r.count(0) * v for r, v in p.items() if r.count(1) % 2 == 0)
    print('check n=%d: Q+ = %.12f, sector sum = %.12f' % (n, (SA + SB) / 2, qp))
for n in range(1, 7):
    C, RM, RN, m, obj = build(n)
    objp = np.array([((c[1] % 2) == 0) * (-0.5) ** c[0] for c in C]) * m
    k = len(C); i0 = C.index((n, 0, 0))
    res = linprog(objp, A_ub=-RN, b_ub=np.zeros(k),
                  A_eq=np.vstack([RM - np.eye(k), m[None, :], RN[i0][None, :]]),
                  b_eq=np.concatenate([np.zeros(k), [1.0], [0.0]]), bounds=[(0, None)] * k, method='highs')
    print('n=%d two-replica LP min Q^+ = %+.5f' % (n, res.fun))
