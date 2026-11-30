"""T10: (a) F_3-linear string codes S_C = span{|c> : c in C} are admissible (weight spaces of the finite group
{(x)_s Z^{a_s} : a in C^perp}); test (i), the remainder (ii) adversarially, and the two-sided core.
(b) torus decomposition of GHZ_3: remainder coefficients = q_m(|j^m><w|) = 2^{-|A(j,w)|}.
(c) products of blocks (Theorem D_G): Alt^2 (weight 0) (x) GHZ_3(2) (weight 2) at n = 4; Alt^2 (x) GHZ_3(3) at n = 5."""
import numpy as np, itertools
from d2lib import *
from advlib import adv_min

rng = np.random.default_rng(21)
e = np.eye(3)

def string_space(strings, m):
    return np.array([kron_all([e[c] for c in s]) for s in strings]).T.astype(complex)

# (a) codes at m = 3
codes = {
    'parity code {sum = 0 mod 3} (9 strings)': [s for s in itertools.product(range(3), repeat=3) if sum(s) % 3 == 0],
    'repetition code (GHZ_3)': [(j, j, j) for j in range(3)],
    'code span{(1,2,0)} (3 strings)': [((k) % 3, (2 * k) % 3, 0) for k in range(3)],
    'NONLINEAR {000,111,012} (control)': [(0, 0, 0), (1, 1, 1), (0, 1, 2)],
    'NONLINEAR {000,011,101,110} (control)': [(0, 0, 0), (0, 1, 1), (1, 0, 1), (1, 1, 0)],
}
for name, strs in codes.items():
    B = string_space(strs, 3)
    adm = admissibility(B, (3, 3, 3))
    for r in [0, 1]:
        n = 3 + r; dd = (3,) * n
        BR = np.kron(np.eye(3 ** r), B); Q = BR @ BR.conj().T
        gap = adv_min(BR, dd, Q=Q, c=1.0, nst=4, rng=rng)
        core = adv_min(BR, dd, BC=BR, nst=4, rng=rng)
        print('%-42s |R|=%d adm %.1e  min[q(C)-q(CQ)]/|C|^2 %+.2e  two-sided min %+.2e' % (name, r, adm, gap, core), flush=True)

# (b) GHZ torus coefficients
m = 4
worst = 0
for j in range(3):
    for w in itertools.product(range(3), repeat=m):
        if len(set(w)) == 1: continue
        Y = np.outer(kron_all([e[j]] * m), kron_all([e[x] for x in w]))
        A = sum(1 for x in w if x == j)
        worst = max(worst, abs(q(Y, (3,) * m) - 2.0 ** (-A)))
print('(b) max |q_4(|j^4><w|) - 2^{-|A|}| =', worst)

# (c) products
F = np.zeros((9, 9))
for i in range(3):
    for k in range(3):
        F[3 * k + i, 3 * i + k] = 1
w_, V_ = np.linalg.eigh(F); Balt = V_[:, w_ < 0].astype(complex)
for mg in [2, 3]:
    G = string_space([(j,) * mg for j in range(3)], mg)
    BR = np.kron(Balt, G); n = 2 + mg; dd = (3,) * n
    v = adv_min(BR, dd, nst=4, rng=rng)
    print('(c) range in Alt^2 (x) GHZ_3(%d), any co-range, n=%d: min q/|C|^2 = %+.2e' % (mg, n, v), flush=True)
