# LP relaxation for SC: f(k,b) = ||Tr_{J (+A if b)} Theta||^2, |J|=k, Theta=uv^dag on H(x)A, d=3, dA=2
# constraints: mu>=0 (antisym pattern law of u(x)v over n+1 sites), lambda>=0 (Phi-pattern/click law), slice f(k,1)=0 k>=2
import numpy as np, sys
from scipy.optimize import linprog
from math import comb
def run(n,d=3,dA=2,extra=True):
    idx={(k,b):k*2+b for k in range(n+1) for b in range(2)}
    N=len(idx)
    A_ub=[];b_ub=[]
    # mu(m,beta)>=0
    for m in range(n+1):
        for beta in range(2):
            row=np.zeros(N)
            for k in range(n+1):
                for b in range(2):
                    s=0
                    for t in range(0,min(m,k)+1):
                        s+=comb(m,t)*comb(n-m,k-t)*(-1)**t
                    row[idx[(k,b)]]+=s*(-1)**(b*beta)
            A_ub.append(-row);b_ub.append(0)
    # lambda(m,kappa)>=0
    for m in range(n+1):
        for kap in range(2):
            row=np.zeros(N)
            for k in range(m,n+1):
                for b in range(kap,2):
                    row[idx[(k,b)]]+=comb(n-m,k-m)*(-1)**(k-m+b-kap)/(d**k*dA**b)
            A_ub.append(-row);b_ub.append(0)
    A_eq=[];b_eq=[]
    r=np.zeros(N);r[idx[(0,1)]]=1;A_eq.append(r);b_eq.append(1)
    for k in range(2,n+1):
        r=np.zeros(N);r[idx[(k,1)]]=1;A_eq.append(r);b_eq.append(0)
    c=np.zeros(N);c[idx[(0,1)]]=2;c[idx[(1,1)]]=-n  # f(1,1) is per-site value, n sites
    res=linprog(c,A_ub=np.array(A_ub),b_ub=b_ub,A_eq=np.array(A_eq),b_eq=b_eq,bounds=[(0,None)]*N,method='highs')
    return res
for n in range(2,int(sys.argv[1])+1):
    res=run(n)
    print(n,res.status,res.fun, 'S1max=',None if res.x is None else res.x[3]*n)
