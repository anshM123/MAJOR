import numpy as np, itertools
from dimlib import *
n=3; rng=np.random.default_rng(1)
U=rng.standard_normal((27,2))+1j*rng.standard_normal((27,2)); V=rng.standard_normal((27,2))+1j*rng.standard_normal((27,2))
C=U@V.conj().T
# brute force q
def ptr(C,n,J):
    Y=C.reshape([3]*(2*n)); m=n
    for i in sorted(J,reverse=True):
        Y=np.trace(Y,axis1=i,axis2=m+i); m-=1
    return Y
qb=sum((-S)**len(J)*np.linalg.norm(ptr(C,n,J))**2 for k in range(n+1) for J in itertools.combinations(range(n),k))
print(qb, q(C,n))
pk=click_law(C,n); print(pk, pk.sum(), (pk*(-0.2)**np.arange(n+1)).sum(), ratio(C,n))
C,f=minimise(3,seed=0); print('min n=3',f, ratio(C,3))
