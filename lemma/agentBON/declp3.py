# decomposable certificate in lambda-language: find p_k>=0 with  h(c) - sum_k p_k phi_k(c) >= 0  for c=0..n
import numpy as np
from scipy.optimize import linprog
from math import comb
def phi(n,d,k,c): return 2.0**-n*sum(comb(c,t)*comb(n-c,k-t)*(1-d)**t*(1+d)**(c-t) for t in range(0,min(c,k)+1))
def h(d,c): return 1 - d*c + d*d*c*(c-1)/2
def solve(n,d):
    A = np.array([[phi(n,d,k,c) for k in range(n+1)] for c in range(n+1)])
    b = np.array([h(d,c) for c in range(n+1)])
    # maximize margin t: A p + t <= b
    res = linprog(np.r_[np.zeros(n+1), -1], A_ub=np.c_[A, np.ones(n+1)], b_ub=b, bounds=[(0,None)]*(n+1)+[(None,1)])
    return res
for d in (2,3,4,5):
    for n in range(3, 10):
        r = solve(n,d); print(d, n, "margin", round(-r.fun,5), "p", np.round(r.x[:-1],4))
