import numpy as np, itertools
from scipy.optimize import minimize
rng=np.random.default_rng(1)
def q(D,n,s):
    T=D.reshape([3]*(2*n)); tot=0
    for J in itertools.product([0,1],repeat=n):
        Y=T
        for i in reversed(range(n)):
            if J[i]: Y=np.trace(Y,axis1=i,axis2=i+Y.ndim//2)
        tot+=(-s)**sum(J)*np.sum(abs(Y)**2)
    return tot
def mk(p):
    p=p[:72]+1j*p[72:]; U=p[:18].reshape(9,2); V=p[18:36].reshape(9,2); return U@V.conj().T
def f1(p):   # flat gap at s=1/2
    X=mk(p); sv=np.linalg.svd(X,compute_uv=False); N=np.sum(abs(X)**2)
    return (q(X,2,0.5)-0.25*(sv[0]-sv[1])**2)/N
def f2(p):   # core claim at s=2/5
    X=mk(p); sv=np.linalg.svd(X,compute_uv=False); N=np.sum(abs(X)**2)
    return (q(X,2,0.4)-0.12*(N+2*(sv[0]-sv[1])**2))/N
for name,f in [('flatgap s=1/2',f1),('core s=2/5',f2)]:
    best=9
    for t in range(40):
        r=minimize(f,rng.standard_normal(144),method='L-BFGS-B',options={'maxiter':3000})
        best=min(best,r.fun)
    print(name,'min normalized slack',best)
