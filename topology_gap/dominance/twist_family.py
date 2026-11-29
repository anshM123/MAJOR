#!/usr/bin/env python3
"""Horizon multitwist family M_n = T_{c_R}^{n_R} T_{c_A}^{n_A} T_{c_B}^{n_B} (M_*), n in Z^3.

H_1(Y) basis: a_x = [D(sigma_xC)] (doubled seams, meridians of M_*), b_x = [cuff x], x in {R,A,B},
<a_x, b_y> = delta_xy.  Meridian Lagrangian of M_n:  L_n = span{a_x + n_x b_x}.
P-curve classes: D(sigma_xC) = a_x,  D(sigma_xy) = +-(a_x - a_y)  (a doubled hexagon is a pair of pants).
A P-curve can be M_n-compressible only if its class lies in L_n (necessary condition).
We list, for each n != 0, the P-curves excluded from every M_n-compressible multicurve, and check
(i) L_n are pairwise distinct, (ii) at least two eps-seam curves are always excluded.
"""
import itertools
import sympy as sp

X = ['R', 'A', 'B']
idx = {x: i for i, x in enumerate(X)}


def vec(a=None, b=None):
    v = [0] * 6
    for x, c in (a or {}).items():
        v[idx[x]] += c
    for x, c in (b or {}).items():
        v[3 + idx[x]] += c
    return sp.Matrix(v)


P = {  # name: (class, seam type)
    'RC': (vec({'R': 1}), 'eps'), 'AC': (vec({'A': 1}), 'eps'), 'BC': (vec({'B': 1}), 's'),
    'RA': (vec({'R': 1, 'A': -1}), 's'), 'RB': (vec({'R': 1, 'B': -1}), 'eps'),
    'AB': (vec({'A': 1, 'B': -1}), 'eps'),
}


def lagr(n):
    return sp.Matrix.hstack(*[vec({x: 1}, {x: n[idx[x]]}) for x in X])


def in_span(M, v):
    return M.rank() == sp.Matrix.hstack(M, v).rank()


R = range(-2, 3)
spans = {}
worst = 99
for n in itertools.product(R, repeat=3):
    L = lagr(n)
    rref = L.T.rref()[0]
    spans.setdefault(tuple(rref), []).append(n)
    if n == (0, 0, 0):
        assert all(in_span(L, c) for c, _ in P.values())
        continue
    excl = [k for k, (c, typ) in P.items() if not in_span(L, c)]
    neps = sum(P[k][1] == 'eps' for k in excl)
    worst = min(worst, neps)
    if sum(abs(t) for t in n) == 1:
        print('n =', n, ' excluded P-curves:', excl, ' (# eps:', neps, ')')
print('distinct Lagrangians:', len(spans), 'of', len(R) ** 3, '-> all distinct:', all(len(v) == 1 for v in spans.values()))
print('minimum number of excluded eps-curves over n != 0:', worst)
