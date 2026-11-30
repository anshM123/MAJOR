# Is the BON kernel K = sum_B f(|B|) Pi_B decomposable (K = P + Q^Gamma, P,Q>=0) at local dim d?
# maximize the margin: f(k) - g(k) >= tau, find max tau (feasible iff tau>=0)
import numpy as np
from scipy.optimize import linprog
from math import comb
def run(n, d, coef=None):
    f = [(( (n-1-2*k)**2 - (n-1))/2) for k in range(n+1)]
    # variables q_0..q_n, tau ; maximize tau s.t. g(k) + tau <= f(k)
    A = []; b = []
    for k in range(n+1):
        row = []
        for c in range(n+1):
            g = 0.0
            for t in range(0, min(k,c)+1):
                if c-t > n-k: continue
                g += comb(k,t)*comb(n-k,c-t)*(-1/d)**t*(1/d)**(c-t)*(1+1/d)**(k-t)*(1-1/d)**(n-k-c+t)
            row.append(g)
        A.append(row+[1.0]); b.append(f[k])
    res = linprog([0]*(n+1)+[-1], A_ub=A, b_ub=b, bounds=[(0,None)]*(n+1)+[(None,0)])
    return -res.fun if res.status==0 else None, res
for n in range(2, 11):
    print(n, [ (d, round(run(n,d)[0],4)) for d in (2,3,4,5,8,20)])
