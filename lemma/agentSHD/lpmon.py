"""LP: is MON_n (sum_k Delta_k A_k >= 0) implied by the state enumerator constraints A>=0, B>=0, shadow>=0, A_0=1, B_0<=1 ?"""
import sys; sys.path.insert(0, '/home/user/MAJOR/lemma/agentSHD')
import numpy as np
from fractions import Fraction as Fr
from scipy.optimize import linprog
from lp1 import mats
from mon import Delta
for n in range(2, 13):
    MP, MB, MG = mats(n)
    obj = np.array([float(Delta(n, k)) / 2 ** n for k in range(n + 1)])
    A_ub = list(-MB) + list(-MP) + [MB[0]]; b_ub = [0] * (2 * n + 2) + [1]
    r = linprog(obj, A_ub=np.array(A_ub), b_ub=b_ub, A_eq=[np.eye(n + 1)[0]], b_eq=[1], bounds=[(0, None)] * (n + 1))
    print(n, r.status, round(r.fun, 6) if r.status == 0 else r.message[:30])
