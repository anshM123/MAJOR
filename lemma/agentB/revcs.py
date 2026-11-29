# test reverse CS: b(X,Y) >= sqrt(b(X,X) b(Y,Y)),  b(X,Y)=<uv|W|uv>, b(X,X)=<uu|W|uu>
import numpy as np,sys
from scipy.optimize import minimize as smin
rng=np.random.default_rng(2)
def Wop(n):
    F=np.eye(9).reshape(3,3,3,3).transpose(0,1,3,2).reshape(9,9)
    W1=np.eye(9)-F/2; W=np.array([[1.]])
    for k in range(n): W=np.kron(W,W1)
    N=3**n; perm=[2*k for k in range(n)]+[2*k+1 for k in range(n)]
    return W.reshape((3,)*(4*n)).transpose(perm+[p+2*n for p in perm]).reshape(N*N,N*N)
for n in [1,2,3]:
    W=Wop(n); N=3**n
    def f(x):
        u=x[:N];v=x[N:]
        u=u/np.linalg.norm(u); v=v/np.linalg.norm(v)
        uv=np.kron(u,v);uu=np.kron(u,u);vv=np.kron(v,v)
        return uv@W@uv-np.sqrt((uu@W@uu)*(vv@W@vv))
    best=1e9
    for r in range(30 if n<3 else 8):
        res=smin(f,rng.standard_normal(2*N),method='BFGS')
        best=min(best,res.fun)
    print(n,best,flush=True)
