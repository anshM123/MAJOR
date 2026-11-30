"""Enumerator LP (enum_lp.py constraints) with the endpoint objective at Werner parameter t:
q_N(t, Pi) = (4/3^N) sum_j (1-3t)^{N-j} A_j.  t_c(N) = largest t with LP optimum >= 0 (bisection)."""
import numpy as np
from math import comb
from scipy.optimize import linprog
import enum_lp as E

def lpval(N, t, unif=1):
    Bm = 2 / 3 ** N * E.transform(N, 1, 8, 1, -1)
    Sh = E.transform(N, 4, 2, 1, -1)
    c = np.array([4 / 3 ** N * (1 - 3 * t) ** (N - j) for j in range(N + 1)])
    Aeq = [np.eye(N + 1)[0], np.ones(N + 1)]; beq = [1, 3 ** N / 2]
    for j in range(1, unif + 1):
        Aeq += [np.eye(N + 1)[j], Bm[j]]; beq += [0, 0]
    Aub = np.array(list(-(Bm - np.eye(N + 1))) + list(-Sh))
    Aeq = np.array(Aeq); beq = np.array(beq, float)
    s = np.array([max(1e-300, comb(N, j) * 8.0 ** j / 9.0 ** N * 3.0 ** N / 2) for j in range(N + 1)])
    Aub = Aub * s; Aeq = Aeq * s; cs = c * s
    Aub = Aub / np.abs(Aub).max(1, keepdims=True)
    nr = np.abs(Aeq).max(1, keepdims=True); Aeq = Aeq / nr; beq = beq / nr[:, 0]
    sc = np.abs(cs).max()
    res = linprog(cs / sc, A_ub=Aub, b_ub=np.zeros(len(Aub)), A_eq=Aeq, b_eq=beq,
                  bounds=[(0, None)] * (N + 1), method='highs')
    if res.status != 0:
        return np.nan
    return res.fun * sc / (1 - t) ** N  # normalised by the product value scale

def tc(N, unif=1):
    lo, hi = 1 / 3, 0.5
    if lpval(N, hi, unif) >= 0:
        return 0.5
    for _ in range(40):
        mid = (lo + hi) / 2
        if lpval(N, mid, unif) >= -1e-12: lo = mid
        else: hi = mid
    return lo

if __name__ == '__main__':
    for N in list(range(5, 21)) + [25, 30, 35, 40]:
        print(N, f'{tc(N):.5f}', flush=True)
