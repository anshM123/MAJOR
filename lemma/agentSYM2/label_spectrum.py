"""Joint spectrum (lambda, nu) of the commuting operators T_j on the charge-0 sector, n given.
lambda (S_n irrep of the co-range) is read off from the JM power sums (content sums p1, p2);
Cas_nu from t_1 = (n(n+2) + Cas_lambda - Cas_nu) / (2n)   (proved in SYM2.md, Section 1)."""
import numpy as np, sys, itertools
from fractions import Fraction
from symrange_full import Tj, sn_casimirs


def parts(n):
    for a in range(n, -1, -1):
        for b in range(min(a, n - a), -1, -1):
            c = n - a - b
            if c <= b:
                yield (a, b, c)


def contents(lam):
    return [j - i for i, r in enumerate(lam) for j in range(r)]


def casgl(l):   # gl3 Casimir sum E_ij E_ji on highest weight l
    return sum(li * (li + 4 - 2 * i) for i, li in enumerate(l, 1))


n = int(sys.argv[1])
T = Tj(n)
S1, S2 = sn_casimirs(n)
rng = np.random.default_rng(0)
coef = rng.standard_normal(n + 3)
M = coef[0] * S1 + coef[1] * S2 + sum(coef[j + 2] * T[j] for j in range(1, n + 1))
ev, V = np.linalg.eigh(M)
# group
groups = []
i = 0
while i < len(ev):
    k = i
    while k + 1 < len(ev) and abs(ev[k + 1] - ev[i]) < 1e-7: k += 1
    groups.append(V[:, i:k + 1]); i = k + 1
lamtab = {(sum(contents(l)), sum(c * c for c in contents(l))): l for l in parts(n)}
rows = []
for G in groups:
    v = G[:, 0]
    p1 = round(v @ S1 @ v); p2 = round(v @ S2 @ v)
    lam = lamtab[(p1, p2)]
    t = [Fraction(float(v @ T[j] @ v)).limit_denominator(100000) for j in range(n + 1)]
    casnu = n * (n + 2) + casgl(lam) - 2 * n * t[1]
    rows.append((lam, casnu, G.shape[1], t))
rows.sort()
for lam, casnu, dim, t in rows:
    print(lam, 'Cas_nu=', casnu, 'dim0=', dim, 't=', [str(x) for x in t])
