"""Which two-replica constraints carry the n = 2, 3 proofs?  Drop blocks of the sector LP."""
import numpy as np
from scipy.optimize import linprog
from sector_lp import build

def solve_var(n, use_e=True, use_p=True, use_iso=True, use_mw=True):
    C, RM, RN, m, obj = build(n); k = len(C)
    A_eq = [m[None, :]]; b_eq = [[1.0]]
    if use_mw: A_eq.append(RM - np.eye(k)); b_eq.append(np.zeros(k))
    i0 = C.index((n, 0, 0))
    if use_iso: A_eq.append(RN[i0][None, :]); b_eq.append([0.0])
    # p_{0^n} = 3^{-n} always (trace part of a unit pure state)
    row = np.zeros(k); row[i0] = 1; A_eq.append(row[None, :]); b_eq.append([3.0 ** -n])
    A_ub = []; b_ub = []
    if use_e: A_ub.append(-RN); b_ub.append(np.zeros(k))
    bounds = [(0, None) if use_p else (None, None)] * k
    # always keep the trivial bounds |p| <= 1 so the LP is bounded
    if not use_p: bounds = [(-1, 1)] * k
    res = linprog(obj, A_ub=np.vstack(A_ub) if A_ub else None, b_ub=np.concatenate(b_ub) if b_ub else None,
                  A_eq=np.vstack(A_eq), b_eq=np.concatenate(b_eq), bounds=bounds, method='highs')
    return res.fun if res.status == 0 else res.message

for n in [2, 3, 4]:
    print(n, 'full', solve_var(n), '| no z(x)z block (e>=0)', solve_var(n, use_e=False),
          '| no z(x)zbar block (p>=0)', solve_var(n, use_p=False), '| no isotropy', solve_var(n, use_iso=False))
