import numpy as np, itertools
from lib import *
from merge_lp import cut_coeffs, Es
from fastcut import *
rng = np.random.default_rng(5)
n = 4
z = isotropize(rand_z(n, rng))
e = np.zeros([3]*n)
for tau in itertools.product(range(3), repeat=n):
    e[tau] = two_rep_expect(z, z, [Es[j] for j in tau], n).real
params = rng.standard_normal(18 * (n - 2) + 54)
for sign in [-1, 1]:
    c = cut_coeffs(params, n, sign)
    slow = sum(c[t] * e[t] for t in c)
    # merge_lp normalises G and V to unit norm; do same
    p2 = params.copy(); k = n-2
    for s in range(k):
        nr = np.linalg.norm(p2[18*s:18*s+18]); p2[18*s:18*s+18] /= nr
    nr = np.linalg.norm(p2[18*k:18*k+54]); p2[18*k:18*k+54] /= nr
    fast, nrm = cut_value(p2, n, e, sign)
    print(sign, slow, fast)
