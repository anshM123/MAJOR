"""Profile LP (Tomar Sec. 9 / Lemma 9.1).  Profile a_j = average over |J|=j of ||Tr_J C||^2/||C||^2, a_0=1.
Rows: input polynomial p(S^{r_1},...,S^{r_m}) times prod_l (1+S^{s_l}), size sum r + sum s <= k; row . a >= 0."""
import numpy as np, itertools
from math import comb
from scipy.optimize import linprog
from numpy.polynomial import polynomial as P

def compositions(n, m):  # positive integer m-tuples with sum <= n
    for c in itertools.product(range(1, n+1), repeat=m):
        if sum(c) <= n: yield c

def inputs(tgrid):
    """list of (name, m, function(r-tuple)->poly coeff array) ; m = number of factors of the input"""
    L = []
    def mono(e, c=1.0):
        a = np.zeros(e+1); a[e] = c; return a
    def add(*ps):
        n = max(len(p) for p in ps); out = np.zeros(n)
        for p in ps: out[:len(p)] += p
        return out
    L.append(('I1', 1, lambda r: add(mono(0, 2), mono(r[0], -1))))
    L.append(('I2', 2, lambda r: add(mono(0, 2), mono(r[0], -1), mono(r[1], -1), mono(r[0]+r[1], .5))))
    L.append(('I3', 2, lambda r: add(mono(0, 2), mono(r[0], -1), mono(r[1], 1), mono(r[0]+r[1], -.5))))
    for t in tgrid:   # M2(t), proved by agent K (every d; unequal dims by embedding)
        mu = (1-2*t)*(1-t)
        L.append((f'M2({t:.3f})', 2, lambda r, t=t, mu=mu: add(mono(0, 1-mu), mono(r[0], -t), mono(r[1], -t), mono(r[0]+r[1], t*t))))
    L.append(('EP3', 3, lambda r: add(mono(0, 1), mono(r[0], -.5), mono(r[1], -.5), mono(r[2], -.5),
                                       mono(r[0]+r[1], .25), mono(r[0]+r[2], .25), mono(r[1]+r[2], .25), mono(sum(r), -.125))))
    return L

def rows(k, tgrid, extra=()):
    R = []; names = []
    for name, m, f in list(inputs(tgrid)) + list(extra):
        for r in compositions(k, m):
            base = f(r); rest = k - sum(r)
            # multisets of R-set sizes with total <= rest
            def parts(n, mx):
                yield ()
                for s in range(1, min(n, mx)+1):
                    for p in parts(n-s, s): yield (s,)+p
            for ss in parts(rest, rest):
                poly = base.copy()
                for s in ss:
                    f2 = np.zeros(s+1); f2[0] = 1; f2[s] = 1; poly = P.polymul(poly, f2)
                row = np.zeros(k+1); row[:len(poly)] = poly[:k+1]
                R.append(row); names.append((name, r, ss))
    return np.array(R), names

def lp_min(obj, k, Rw, extra_eq=None):
    """min obj.a over {a: a0=1, Rw a >= 0, 0<=a_j<=2}"""
    A_ub = -Rw[:, 1:]; b_ub = Rw[:, 0]
    res = linprog(obj[1:], A_ub=A_ub, b_ub=b_ub, bounds=[(0, 2)]*k, method='highs')
    return res.fun + obj[0], res
