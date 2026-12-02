# U=V, no-phase instance of sharp FO  <=>  sum_{j in ABC} ||T_{jL}||^2 <= 3 for pure 4-qubit Psi (L = logical qubit)
import numpy as np
from scipy.optimize import minimize
P=[np.array([[0,1],[1,0]]),np.array([[0,-1j],[1j,0]]),np.array([[1,0],[0,-1]])]
def Tnorm2(psi,j):
    psi=psi.reshape(2,2,2,2)
    s=0
    for a in P:
        for b in P:
            ops=[np.eye(2)]*4; ops=list(ops); ops[j]=a; ops[3]=b
            v=np.einsum('ai,bj,ck,dl,ijkl->abcd',*ops,psi)
            s+=abs(np.vdot(psi,v))**2
    return s
def f(p):
    psi=p[:16]+1j*p[16:]; psi=psi/np.linalg.norm(psi)
    return -sum(Tnorm2(psi,j) for j in range(3))
rng=np.random.default_rng(0)
best=max(-minimize(f,rng.standard_normal(32)).fun for _ in range(15))
print('max over pure 4-qubit states of sum_j ||T_jL||^2 =',best)
