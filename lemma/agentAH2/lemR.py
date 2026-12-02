import numpy as np,sys
from scipy.optimize import minimize
k,w,n,trials=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]),int(sys.argv[4]); rng=np.random.default_rng(int(sys.argv[5]))
worst=-9
def iso(p):
    M=(p[:n*k]+1j*p[n*k:]).reshape(n,k); Q,R=np.linalg.qr(M); return Q*np.sign(np.diag(R)).conj()  # n x k isometry
for tr in range(trials):
    S=rng.standard_normal((w,k,k))+1j*rng.standard_normal((w,k,k)); S=S+S.transpose(0,2,1); S/=np.linalg.norm(S)
    def obj(p):
        U=iso(p); D=np.einsum('ib,wbc,ic->wi',U,S,U)
        return np.sqrt((abs(D)**2).sum(0)).sum()
    best=min(minimize(obj,rng.standard_normal(2*n*k),method='BFGS').fun for s in range(6))
    worst=max(worst,best-1)
print('k=%d w=%d n=%d worst: %.4f'%(k,w,n,worst))
