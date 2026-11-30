# LP: max S1-S2 over symmetric mu on patterns, mu>=0, Fourier>=0, plus support on even |B| (x=y case)
import numpy as np
from scipy.optimize import linprog
from math import comb
def kraw(n, j, b): return sum((-1)**t*comb(b,t)*comb(n-b,j-t) for t in range(j+1))
for n in range(2, 13):
    F = np.array([[kraw(n,j,b)/comb(n,j) for b in range(n+1)] for j in range(n+1)])
    obj = -(n*F[1]-comb(n,2)*F[2])
    bounds = [(0,None) if b%2==0 else (0,0) for b in range(n+1)]
    res = linprog(obj, A_ub=-F[1:], b_ub=np.zeros(n), A_eq=np.ones((1,n+1)), b_eq=[1], bounds=bounds)
    print(n, round(-res.fun,6), np.round(res.x,4))
