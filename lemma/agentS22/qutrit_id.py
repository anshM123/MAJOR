# check: sum_J (-1)^|J| ||Tr_J C||^2 = sum_{a in [3]^n} <M_a, M_a^T>,  M_a = C eps_a^T, eps_a = (x) eps_{a_i},
# eps_0=|1><2|-|2><1|, eps_1=|2><0|-|0><2|, eps_2=|0><1|-|1><0|  (qutrits, any C)
import numpy as np, itertools
from functools import reduce
rng=np.random.default_rng(2)
def ptr(C,J,n,d=3):
    T=C.reshape((d,)*(2*n))
    for j in sorted(J,reverse=True): T=np.trace(T,axis1=j,axis2=j+T.ndim//2)
    m=d**(n-len(J)); return T.reshape(m,m)
e=[]
for (i,j) in [(1,2),(2,0),(0,1)]:
    M=np.zeros((3,3)); M[i,j]=1; M[j,i]=-1; e.append(M)
for n in [1,2,3]:
    D=3**n; C=rng.normal(size=(D,D))+1j*rng.normal(size=(D,D))
    lhs=sum((-1)**k*np.linalg.norm(ptr(C,list(J),n))**2 for k in range(n+1) for J in itertools.combinations(range(n),k))
    rhs=0
    for a in itertools.product(range(3),repeat=n):
        E=reduce(np.kron,[e[x] for x in a]); M=C@E.T; rhs+=np.real(np.vdot(M,M.T))
    print(n,lhs,rhs)
