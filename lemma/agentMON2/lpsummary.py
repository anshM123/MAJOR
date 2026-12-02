"""Certified LP points (exact rational pattern vectors P_k, symmetric) that satisfy whole families of VALID linear pattern
inequalities but violate T1_n / MON_n:  such families can never prove T1_n / MON_n.  Slacks are evaluated in floating point
on the exact rational points (all constraint rows have small rational entries)."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, math
from fractions import Fraction as Fr
from olib import wT1, wMON
from convlp import a_coeffs
import plp, plp4
def sym_rows_plp(n, d):
    A, names, allT = plp.families(n, d)
    sz = np.array([len(T) for T in allT])
    As = np.array([[r[sz == k].sum() for k in range(n+1)] for r in A])/np.array([math.comb(n, k) for k in range(n+1)])[None, :]
    return As
def report(tag, P, rows, n, d):
    Pf = np.array([float(x) for x in P])
    slack = rows @ Pf
    print(f'{tag}: P* = {[str(x) for x in P]}  min slack over {len(rows)} valid rows = {slack.min():.2e}  '
          f'T1 = {sum(wT1(k,n,d)*P[k] for k in range(n+1))}  MON = {sum(wMON(k,n,d)*P[k] for k in range(n+1))}')
# n = 4: patterns + mixedness + block stars (all qubit centres) + measured stars
P4 = [Fr(9, 16), Fr(7, 48), Fr(3, 16), Fr(5, 48), Fr(0)]
report('[LP4] n=4 d=2 (stars: blocks, any qubit centre, measured; patterns; mixedness)', P4, sym_rows_plp(4, 2), 4, 2)
# GS_4 at that point:
print('       GS_4(P*) =', sum((-1)**k*math.comb(k, 2)*P4[k] for k in range(5)), ' (GS_4 cuts it off)')
# n = 5: + GS_m on all block partitions of measured branches, any qubit purifier, T1_{<5} induction rows
P5 = [Fr(1, 3), Fr(5, 24), Fr(5, 12), Fr(0), Fr(0), Fr(1, 24)]
rows5 = plp4.build(5)
mix = a_coeffs(5)[1:]; lb = np.array([1/min(2**m, 2*2**(5-m)) for m in range(1, 6)])
rows_all = np.r_[rows5, np.eye(6)]
report('[LP5] n=5 d=2 (GS_m all blocks/purifiers/measurements, T1_{m<5} induction, stars, patterns)', P5, rows_all, 5, 2)
print('       mixedness slacks a_m - lb:', np.round(mix @ np.array([float(x) for x in P5]) - lb, 4))
