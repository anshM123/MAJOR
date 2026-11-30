# ratio S1/||C||^2 along local-similarity orbits A C A^{-1} of the padded GHZ-W example (n=5, qutrits)
import numpy as np, itertools
from functools import reduce
from scipy.linalg import expm
rng=np.random.default_rng(5)
def ket(bits): v=np.zeros(3**len(bits)); v[np.ravel_multi_index(bits,(3,)*len(bits))]=1; return v
x1=ket((0,0,0))+ket((1,1,1)); x2=ket((1,0,0))+ket((0,1,0))+ket((0,0,1))
sy=np.array([[0,-1j,0],[1j,0,0],[0,0,0]]); E=np.zeros((3,3)); E[0,1]=1
C=reduce(np.kron,[(np.outer(x1,x2)-np.outer(x2,x1))@reduce(np.kron,[sy]*3),E,E]); n=5
def ptr(C,J):
    T=C.reshape((3,)*(2*n))
    for j in sorted(J,reverse=True): T=np.trace(T,axis1=j,axis2=j+T.ndim//2)
    m=3**(n-len(J)); return T.reshape(m,m)
def ratio(C):
    s1=sum(np.linalg.norm(ptr(C,[i]))**2 for i in range(n)); s2=sum(np.linalg.norm(ptr(C,list(J)))**2 for J in itertools.combinations(range(n),2))
    return s1/np.linalg.norm(C)**2, s2/np.linalg.norm(C)**2
print("t=0", ratio(C))
H=[rng.normal(size=(3,3))+1j*rng.normal(size=(3,3)) for _ in range(n)]
for kind in ['hermitian','antihermitian']:
    for t in [0.3,0.1,0.03,0.01]:
        hs=[(h+h.conj().T)/2 if kind=='hermitian' else (h-h.conj().T)/2 for h in H]
        A=reduce(np.kron,[expm(t*h) for h in hs]); Ai=reduce(np.kron,[expm(-t*h) for h in hs])
        r,p=ratio(A@C@Ai); print(kind,t,"ratio",r,"2-ratio",2-r,"(2-ratio)/t^2",(2-r)/t**2,"pairmass",p)
