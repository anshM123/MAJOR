"""Exact certificate that the ((N,2,2))_3 enumerator LP (A_0 = 1, A_1 = B_1 = 0, sum A = 3^N/2, B >= A >= 0, shadow >= 0)
has a feasible point with q_N(t) < 0: an interior float point is rounded to rationals, the equalities are restored
exactly by solving for three coordinates, and every constraint is checked in exact arithmetic."""
import sys
from fractions import Fraction as Fr
from math import comb
import numpy as np
from scipy.optimize import linprog
import enum_lp as E
from exact_lp_vertex import T_exact

def run(N, t):
    t = Fr(t)
    Bm = 2 / 3 ** N * E.transform(N, 1, 8, 1, -1); Sh = E.transform(N, 4, 2, 1, -1)
    s = np.array([comb(N, j) * 8.0 ** j / 9.0 ** N * 3.0 ** N / 2 for j in range(N + 1)])
    c = np.array([4 / 3 ** N * float(1 - 3 * t) ** (N - j) for j in range(N + 1)]) * s
    G = np.array(list(Bm - np.eye(N + 1)) + list(Sh)) * s
    G = np.vstack([G, np.eye(N + 1) * s])
    G /= np.abs(G).max(1, keepdims=True)
    Aeq = np.array([np.eye(N + 1)[0], np.ones(N + 1), np.eye(N + 1)[1], Bm[1]]) * s
    beq = np.array([1, 3 ** N / 2, 0, 0.])
    # drop the A_1 >= 0 row (A_1 = 0 exactly) and B_1 - A_1 row
    keep = [i for i in range(len(G)) if i not in (1, 2 * (N + 1) + 1)]
    G = G[keep]
    # first: optimum
    nr = np.abs(Aeq).max(1, keepdims=True); Aeqs = Aeq / nr; beqs = beq / nr[:, 0]
    cs = c / np.abs(c).max()
    r0 = linprog(cs, A_ub=-G, b_ub=np.zeros(len(G)), A_eq=Aeqs, b_eq=beqs, bounds=[(None, None)] * (N + 1), method='highs')
    # second: maximise margin m subject to objective <= opt/2
    n = N + 1
    cc = np.zeros(n + 1); cc[-1] = -1
    Aub = np.hstack([-G, np.ones((len(G), 1))])
    Aub = np.vstack([Aub, np.append(cs, 0)])
    bub = np.append(np.zeros(len(G)), r0.fun / 2)
    r1 = linprog(cc, A_ub=Aub, b_ub=bub, A_eq=np.hstack([Aeqs, np.zeros((4, 1))]), b_eq=beqs,
                 bounds=[(None, None)] * n + [(0, 1)], method='highs')
    u = r1.x[:n]; A = u * s
    x = [Fr(float(v)).limit_denominator(10 ** 12) for v in A]
    TB = T_exact(N, 1, 8, 1, -1); TS = T_exact(N, 4, 2, 1, -1)
    BmE = [[Fr(2, 3 ** N) * TB[i][j] for j in range(n)] for i in range(n)]
    # restore equalities: A_0 = 1, A_1 = 0, then solve sum = 3^N/2 and B_1 = 0 for A_{N-1}, A_N
    x[0] = Fr(1); x[1] = Fr(0)
    i1, i2 = N - 1, N
    rest_sum = sum(x[j] for j in range(n) if j not in (i1, i2))
    rest_B1 = sum(BmE[1][j] * x[j] for j in range(n) if j not in (i1, i2))
    # solve [1 1; b1 b2] [a1 a2] = [3^N/2 - rest_sum, -rest_B1]
    a11, a12, a21, a22 = Fr(1), Fr(1), BmE[1][i1], BmE[1][i2]
    r1_, r2_ = Fr(3 ** N, 2) - rest_sum, -rest_B1
    det = a11 * a22 - a12 * a21
    x[i1] = (r1_ * a22 - a12 * r2_) / det; x[i2] = (a11 * r2_ - a21 * r1_) / det
    B = [sum(BmE[i][j] * x[j] for j in range(n)) for i in range(n)]
    S = [sum(TS[i][j] * x[j] for j in range(n)) for i in range(n)]
    ok = all(v >= 0 for v in x) and all(B[i] >= x[i] for i in range(n)) and all(v >= 0 for v in S) \
        and B[1] == 0 and x[1] == 0 and sum(x) == Fr(3 ** N, 2) and x[0] == 1
    qv = sum(Fr(4, 3 ** N) * (1 - 3 * t) ** (N - j) * x[j] for j in range(n))
    return ok, qv, x, r1.x[-1]

if __name__ == '__main__':
    N = int(sys.argv[1]); t = Fr(sys.argv[2])
    ok, qv, x, m = run(N, t)
    print(f'N={N} t={t}: exact feasible {ok}, margin {m:.2e}, q_N(t) = {float(qv):.6e} (exact rational, '
          f'{len(str(qv.denominator))}-digit denominator), product scale (1-t)^N = {float((1-t)**N):.3e}')
