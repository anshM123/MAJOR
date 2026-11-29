# abstract test: G = I + K, K_ij (dxd) blocks, ||K_ij||_1 <= 1 (Hermitian block structure). max lambda1+lambda2 ?
import numpy as np,sys
from scipy.optimize import minimize
d,k=int(sys.argv[1]),int(sys.argv[2]); rng=np.random.default_rng(0)
pairs=[(i,j) for i in range(k) for j in range(i+1,k)]
def build(x):
    z=(x[:len(x)//2]+1j*x[len(x)//2:]).reshape(len(pairs),d,d)
    G=np.eye(k*d,dtype=complex)
    for p,(i,j) in enumerate(pairs):
        K=z[p]; K=K/max(1,np.linalg.svd(K,compute_uv=False).sum())
        G[i*d:(i+1)*d,j*d:(j+1)*d]=K; G[j*d:(j+1)*d,i*d:(i+1)*d]=K.conj().T
    return G
def f(x):
    ev=np.linalg.eigvalsh(build(x)); pen=1e3*max(0,-ev[0])**2
    return -(ev[-1]+ev[-2])+pen
best=0
for s in range(20):
    r=minimize(f,rng.standard_normal(2*len(pairs)*d*d),method='Nelder-Mead',options={'maxiter':40000,'xatol':1e-10,'fatol':1e-12})
    r=minimize(f,r.x,method='Powell')
    ev=np.linalg.eigvalsh(build(r.x)); best=max(best,ev[-1]+ev[-2])
print(d,k,'abstract max l1+l2 =',best,'k+1=',k+1)
