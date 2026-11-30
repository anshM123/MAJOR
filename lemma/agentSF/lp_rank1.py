# sanity: rank-one slice LP (no aux): mu>=0, lambda>=0, f(k)=0 k>=2 -> expect S1<=1
import numpy as np
from scipy.optimize import linprog
from math import comb
for n in range(2,8):
    N=n+1; A=[];b=[]
    for m in range(n+1):
        row=np.array([sum(comb(m,t)*comb(n-m,k-t)*(-1)**t for t in range(min(m,k)+1)) for k in range(n+1)],float)
        A.append(-row); b.append(0)
    Aeq=[np.eye(N)[0]]+[np.eye(N)[k] for k in range(2,N)]; beq=[1]+[0]*(N-2)
    c=np.zeros(N); c[1]=-n
    r=linprog(c,A_ub=A,b_ub=b,A_eq=Aeq,b_eq=beq,bounds=[(0,None)]*N,method='highs'); print(n,-r.fun)
