import numpy as np
from fractions import Fraction
from symrange_full import Tj, sn_casimirs

def parts(n):
    for a in range(n, -1, -1):
        for b in range(min(a, n - a), -1, -1):
            c = n - a - b
            if c <= b and c >= 0:
                yield (a, b, c)

def contents(lam):
    return [j - i for i, r in enumerate(lam) for j in range(r)]

def casgl(l):
    return sum(li * (li + 4 - 2 * i) for i, li in enumerate(l, 1))

def blocks(n):
    """dict (lambda, Cas_nu) -> orthonormal basis (columns) of that block in the charge-0 sector"""
    T = Tj(n); S1, S2 = sn_casimirs(n)
    rng = np.random.default_rng(1)
    co = rng.standard_normal(n + 3)
    M = co[0] * S1 + co[1] * S2 + sum(co[j + 2] * T[j] for j in range(1, n + 1))
    ev, V = np.linalg.eigh(M)
    lamtab = {(sum(contents(l)), sum(c * c for c in contents(l))): l for l in parts(n)}
    out = {}; i = 0
    while i < len(ev):
        k = i
        while k + 1 < len(ev) and abs(ev[k + 1] - ev[i]) < 1e-7: k += 1
        G = V[:, i:k + 1]; v = G[:, 0]
        lam = lamtab[(round(v @ S1 @ v), round(v @ S2 @ v))]
        t1 = float(v @ T[1] @ v) if n >= 1 else 0
        cas = round(n * (n + 2) + casgl(lam) - 2 * n * t1)
        assert (lam, cas) not in out
        out[(lam, cas)] = G; i = k + 1
    return out
