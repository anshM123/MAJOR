import numpy as np
from scipy.optimize import minimize
for d in [2,3]:
  for k in [3,4]:
    if d**k>81: continue
    rng=np.random.default_rng(0); m=d**(k-1)
    def build(p):
        S=0
        for i in range(k):
            u=p[2*m*i:2*m*i+m]+1j*p[2*m*i+m:2*m*(i+1)]; u=u/np.linalg.norm(u)
            Q=np.kron(np.eye(d),np.outer(u,u.conj())).reshape((d,)*(2*k))
            # move copy 0 to position i
            perm=list(range(1,i+1))+[0]+list(range(i+1,k)); perm=perm+[x+k for x in perm]
            Q=np.transpose(Q,np.argsort(perm)).reshape(d**k,d**k)
            S=S+Q
        return S
    f=lambda p: -np.sum(np.linalg.eigvalsh(build(p))[-2:])
    best=min(minimize(f,rng.standard_normal(2*m*k),method='Nelder-Mead' if False else 'L-BFGS-B').fun for _ in range(6))
    print(d,k,'max lambda1+lambda2 =',-best,' k+1=',k+1)
