"""Exact symmetry reduction of the SOS (= real decomposability) question for
f^pm_n(u,v) = v^T P_n^pm(u u^T) v.

Quartic forms (u (x) v)^T G (u (x) v) with G commuting with O(3)^n (acting on
(u_i, v_i) as g (x) g) are G = sum_tau g_tau E_tau (E0,E1,E2 = trace, anti,
traceless-sym projectors of R^3 (x) R^3).  Two such G give the same quartic
form iff G + S(G) agrees, where S is the global swap u<->u' (F<->Omega at all
sites), S = s^{(x) n} on coefficient vectors.  SOS <=> some G >= 0 i.e. g >= 0.
LP: maximise t s.t. (1+S)(g) = (1+S)(g0 - t*ones), g >= 0.
"""
import sys
import numpy as np
from scipy.optimize import linprog
from functools import reduce

# per-site swap on coefficient vectors in the basis (E0,E1,E2); columns = images
s = np.array([[1/3, -1, 5/3],
              [-1/3, 1/2, 5/6],
              [1/3, 1/2, 1/6]])
assert np.allclose(s @ s, np.eye(3)), s @ s


def kron_list(ms):
    return reduce(np.kron, ms)


def g0(n, sign):
    a = np.array([-0.5, 1.0, 1.0])   # I - Omega/2  in E basis
    b = np.array([-0.5, -1.0, 1.0])  # F - Omega/2
    return kron_list([a] * n) + sign * kron_list([b] * n)


def solve(n, sign):
    S = kron_list([s] * n)
    M = np.eye(3 ** n) + S
    g = g0(n, sign)
    one = np.ones(3 ** n)
    # variables (g_1..g_K, t); maximise t
    K = 3 ** n
    A_eq = np.hstack([M, (M @ one)[:, None]])
    b_eq = M @ g
    c = np.zeros(K + 1); c[-1] = -1
    bounds = [(0, None)] * K + [(None, None)]
    r = linprog(c, A_eq=A_eq, b_eq=b_eq, bounds=bounds, method='highs')
    return r


if __name__ == '__main__':
    for n in range(1, int(sys.argv[1]) + 1):
        for sign in (1, -1):
            r = solve(n, sign)
            print(n, '+' if sign > 0 else '-', r.status, 'SOS margin t =', -r.fun if r.status == 0 else None)
