"""Baseline enumerator LP for ((N,2,2))_3 (Prop 19 of support-and-projector-notes, Huber et al. Thm 4 qudit LP):
variables A_0..A_N (A_0 = 1, A_1 = 0), B = (2/3^N) A(x+8y, x-y), B_1 = 0, B_j >= A_j >= 0, shadow
coefficients of A(4x+2y, x-y) >= 0, sum A = 3^N/2.  Objective q_N = (4/3^N) sum_j (-1/2)^{N-j} A_j.
Extra optional constraint families are added by callers."""
import sys
from math import comb
import numpy as np
from scipy.optimize import linprog


def transform(N, p, q, r, s):
    """matrix T with (T A)_m = coefficient of x^{N-m} y^m in sum_j A_j (p x + q y)^{N-j} (r x + s y)^j."""
    T = np.zeros((N + 1, N + 1))
    for j in range(N + 1):
        for h in range(N - j + 1):
            for g in range(j + 1):
                T[h + g, j] += comb(N - j, h) * p ** (N - j - h) * q ** h * comb(j, g) * r ** (j - g) * s ** g
    return T


def lp(N, extra_ub=None, extra_eq=None, ret=False):
    Bm = 2 / 3 ** N * transform(N, 1, 8, 1, -1)
    Sh = transform(N, 4, 2, 1, -1)
    c = np.array([4 / 3 ** N * (-0.5) ** (N - j) for j in range(N + 1)])
    Aeq = [np.eye(N + 1)[0], np.eye(N + 1)[1], Bm[1], np.ones(N + 1)]
    beq = [1, 0, 0, 3 ** N / 2]
    Aub = list(-(Bm - np.eye(N + 1))) + list(-Sh)
    bub = [0] * (2 * (N + 1))
    if extra_ub is not None:
        Aub += list(extra_ub[0]); bub += list(extra_ub[1])
    res = linprog(c, A_ub=np.array(Aub), b_ub=bub, A_eq=np.array(Aeq), b_eq=beq, bounds=[(0, None)] * (N + 1),
                  method='highs')
    if ret:
        return res
    return res.fun, res.x


if __name__ == '__main__':
    for N in range(3, 14):
        v, A = lp(N)
        print(N, f'{v:+.6f}', np.round(A, 3))
