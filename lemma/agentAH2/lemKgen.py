import numpy as np,sys
from scipy.optimize import minimize
from scipy.linalg import expm
k,w,trials=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]); rng=np.random.default_rng(int(sys.argv[4]))
worst=-9
for tr in range(trials):
    S=rng.standard_normal((w,k,k))+1j*rng.standard_normal((w,k,k)); S=S+S.transpose(0,2,1); S/=np.linalg.norm(S)
    def obj(p):
        H=(p[:k*k]+1j*p[k*k:]).reshape(k,k); H=H-H.conj().T; V=expm(H)
        D=np.einsum('ib,wij,jb->wb',V,S,V)
        return np.sqrt((abs(D)**2).sum(0)).sum()
    best=min(minimize(obj,rng.standard_normal(2*k*k),method='BFGS').fun for s in range(4))
    worst=max(worst,best-1)
print('k=%d w=%d worst min-diag-sum minus ||S||: %.4f'%(k,w,worst))
