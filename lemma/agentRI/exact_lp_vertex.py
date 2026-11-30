"""Exact rational check of an LP vertex for the ((N,2,2))_3 enumerator LP at Werner parameter t (rational):
the float vertex's active set is solved in exact arithmetic and every constraint re-checked; prints q_N(t) exactly."""
import sys
from fractions import Fraction as Fr
from math import comb
import numpy as np
import sympy as sp
import lp_t, enum_lp as E

def T_exact(N, p, q, r, s):
    T = [[Fr(0)] * (N + 1) for _ in range(N + 1)]
    for j in range(N + 1):
        for h in range(N - j + 1):
            for g in range(j + 1):
                T[h + g][j] += comb(N - j, h) * Fr(p) ** (N - j - h) * Fr(q) ** h * comb(j, g) * Fr(r) ** (j - g) * Fr(s) ** g
    return T

def check(N, t):
    t = Fr(t)
    from scipy.optimize import linprog
    # float solve (scaled, as in lp_t)
    Bm = 2 / 3 ** N * E.transform(N, 1, 8, 1, -1); Sh = E.transform(N, 4, 2, 1, -1)
    c = np.array([4 / 3 ** N * float(1 - 3 * t) ** (N - j) for j in range(N + 1)])
    Aeq = np.array([np.eye(N + 1)[0], np.ones(N + 1), np.eye(N + 1)[1], Bm[1]]); beq = np.array([1, 3 ** N / 2, 0, 0.])
    Aub = np.array(list(-(Bm - np.eye(N + 1))) + list(-Sh) + list(-np.eye(N + 1)))
    s = np.array([comb(N, j) * 8.0 ** j / 9.0 ** N * 3.0 ** N / 2 for j in range(N + 1)])
    Aubs = Aub * s; Aubs /= np.abs(Aubs).max(1, keepdims=True)
    Aeqs = Aeq * s; nr = np.abs(Aeqs).max(1, keepdims=True); Aeqs /= nr; beqs = beq / nr[:, 0]
    res = linprog(c * s / np.abs(c * s).max(), A_ub=Aubs, b_ub=np.zeros(len(Aubs)), A_eq=Aeqs, b_eq=beqs,
                  bounds=[(None, None)] * (N + 1), method='highs')
    u = res.x
    slack = -(Aubs @ u)
    order = np.argsort(slack)
    # exact system
    TB = T_exact(N, 1, 8, 1, -1); TS = T_exact(N, 4, 2, 1, -1)
    BmE = [[Fr(2, 3 ** N) * TB[i][j] for j in range(N + 1)] for i in range(N + 1)]
    ineq = [[BmE[i][j] - (1 if i == j else 0) for j in range(N + 1)] for i in range(N + 1)] + \
           [TS[i][:] for i in range(N + 1)] + [[Fr(int(i == j)) for j in range(N + 1)] for i in range(N + 1)]
    eqs = [[Fr(int(j == 0)) for j in range(N + 1)], [Fr(1)] * (N + 1), [Fr(int(j == 1)) for j in range(N + 1)], BmE[1]]
    rhs = [Fr(1), Fr(3 ** N, 2), Fr(0), Fr(0)]
    rows = list(eqs); r2 = list(rhs)
    for k in order:
        if len(rows) == N + 1:
            break
        cand = rows + [ineq[k]]
        if sp.Matrix(cand).rank() == len(cand):
            rows = cand; r2.append(Fr(0))
    A = sp.Matrix(rows); b = sp.Matrix(r2)
    x = A.LUsolve(b)
    x = [Fr(int(sp.fraction(v)[0]), int(sp.fraction(v)[1])) for v in x]
    feas = all(sum(r[j] * x[j] for j in range(N + 1)) >= 0 for r in ineq) and \
        all(sum(e[j] * x[j] for j in range(N + 1)) == rr for e, rr in zip(eqs, rhs))
    qv = sum(Fr(4, 3 ** N) * (1 - 3 * t) ** (N - j) * x[j] for j in range(N + 1))
    return feas, qv, x

if __name__ == '__main__':
    N = int(sys.argv[1]); t = Fr(sys.argv[2])
    feas, qv, x = check(N, t)
    print(f'N={N}, t={t}: exact vertex feasible {feas}, q_N(t) = {qv} = {float(qv):.6e}')
    print('A =', [str(v) for v in x])
