"""LU-invariant support-diagonal certificate LP:  find m(s)>=0, kappa:
 (a') c(k) + mpat(k) + kappa(-1)^k >= 0  all k      (cross form becomes pattern-positive)
 (b') c(k) - mpat(k) >= 0  even k                  (self form dominates M)"""
import sys; sys.path.insert(0, '/home/user/MAJOR/lemma/agentSHD')
import numpy as np
from math import comb
from scipy.optimize import linprog
from shd import c_T1, c_T2
def Mks(n, d):
    M = np.zeros((n + 1, n + 1))
    for k in range(n + 1):
        for s in range(n + 1):
            M[k, s] = sum(comb(k, i) * comb(n - k, s - i) * (-(d + 1) / d) ** i * ((d - 1) / d) ** (s - i) * (1 / d) ** (n - s)
                          for i in range(0, min(k, s) + 1) if 0 <= s - i <= n - k)
    return M
def run(n, d, which, t=2/3):
    c = np.array([c_T1(k, t) if which == 'T1' else c_T2(k, t) for k in range(n + 1)])
    M = Mks(n, d)
    # variables: m(0..n) >= 0, kappa free, slack eps: maximise eps
    nv = n + 3
    A, b = [], []
    for k in range(n + 1):   # -(c + M m + kappa(-1)^k) + eps <= 0
        row = np.zeros(nv); row[:n + 1] = -M[k]; row[n + 1] = -(-1) ** k; row[n + 2] = 1; A.append(row); b.append(c[k])
    for k in range(0, n + 1, 2):   # -(c - M m) <= 0
        row = np.zeros(nv); row[:n + 1] = M[k]; A.append(row); b.append(c[k])
    obj = np.zeros(nv); obj[n + 2] = -1
    res = linprog(obj, A_ub=np.array(A), b_ub=b, bounds=[(0, None)] * (n + 1) + [(None, None), (None, 1)])
    return res
for d in [2, 3]:
    for which in ['T1', 'T2']:
        print(d, which, [round(-run(n, d, which).fun, 4) for n in range(2, 9)])
