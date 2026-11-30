"""Dyad (rank-1) M-slice as a classical LP.  For C=uv^dag, per-site Sym/Antisym projectors of u(x)v commute; the
antisym pattern A has law w on {0,1}^n with E[chi_J]=t_J=Tr(rho_J^u rho_J^v)>=0; slice <=> deg w <= M.
q_s = sum_J (-s)^{|J|} t_J.  Symmetrised LP over c_k=t_J (|J|=k)."""
import numpy as np
from scipy.optimize import linprog
from math import comb
def kraw(k,a,n): return sum((-1)**j*comb(a,j)*comb(n-a,k-j) for j in range(k+1))
def lp(n,M,s,nonneg=True):
    obj=np.array([(-s)**k*comb(n,k) for k in range(1,M+1)])
    # w(a) >= 0 : 1 + sum_k c_k K_k(a) >= 0  ->  -sum c_k K_k(a) <= 1
    Aub=np.array([[-kraw(k,a,n) for k in range(1,M+1)] for a in range(n+1)]); bub=np.ones(n+1)
    res=linprog(obj,A_ub=Aub,b_ub=bub,bounds=[(0,None) if nonneg else (None,None)]*M,method='highs')
    return 1+res.fun, res.x
for s in [0.4,0.5]:
    for M in [1,2,3,4]:
        vals=[lp(n,M,s)[0] for n in range(M,M+9)]
        print("s=%.2f M=%d (1-s)^M=%.5f  LP min n=M..M+8:"%(s,M,(1-s)**M),np.round(vals,5))
print("without t_J>=0:",[round(lp(n,2,0.4,False)[0],5) for n in range(2,10)])
