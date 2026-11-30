import numpy as np
from scipy.optimize import linprog
from math import comb
from fractions import Fraction
def gmat(n,d):
    G = np.zeros((n+1,n+1))
    for k in range(n+1):
        for c in range(n+1):
            for t in range(0, min(k,c)+1):
                if c-t > n-k: continue
                G[k,c] += comb(k,t)*comb(n-k,c-t)*(-1/d)**t*(1/d)**(c-t)*(1+1/d)**(k-t)*(1-1/d)**(n-k-c+t)
    return G
d = 2
for n in range(2, 11):
    f = np.array([((n-1-2*k)**2-(n-1))/2 for k in range(n+1)])
    G = gmat(n,d)
    # q_c here is the total weight on level c (sum over |C|=c with equal weights), G computed as sum over C, so divide
    res = linprog(np.ones(n+1), A_ub=G, b_ub=f, bounds=[(0,None)]*(n+1))
    q = res.x; print(n, "q:", np.round(q,4), " slack p:", np.round(f-G@q,4))
