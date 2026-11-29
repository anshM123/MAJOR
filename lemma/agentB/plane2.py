# plane-restricted region via Pauli weights: q_t(C)=2^-n sum_P |C_P|^2 prod_{s:P_s=I}(1-2t_s)
# C = u v^T + s v u^T, u,v in (R^2)^n ; robust BFGS minimisation of q/(|u|^2|v|^2)
import numpy as np, itertools, sys
from scipy.optimize import minimize as smin
P1=[np.eye(2),np.array([[1,0],[0,-1.]]),np.array([[0,1],[1,0.]]),np.array([[0,1],[-1,0.]])]
def basis(n):
    Ps=[];labs=[]
    for lab in itertools.product(range(4),repeat=n):
        M=np.array([[1.]])
        for l in lab: M=np.kron(M,P1[l])
        Ps.append(M);labs.append(lab)
    return np.array(Ps),labs
_cache={}
def setup(n):
    if n not in _cache: _cache[n]=basis(n)
    return _cache[n]
def qval(u,v,ts,s):
    n=len(ts); Ps,labs=setup(n)
    C=np.outer(u,v)+s*np.outer(v,u)
    cP=np.einsum('pij,ij->p',Ps,C)
    w=np.array([np.prod([1-2*t for t,l in zip(ts,lab) if l==0]) for lab in labs])
    return (2.**-n)*np.sum(w*cP**2)
def minq(ts,s,restarts=40,rng=np.random.default_rng(0)):
    n=len(ts);N=2**n;best=np.inf
    f=lambda x: qval(x[:N]/np.linalg.norm(x[:N]),x[N:]/np.linalg.norm(x[N:]),ts,s)
    for r in range(restarts):
        res=smin(f,rng.standard_normal(2*N),method='BFGS',options={'gtol':1e-10})
        best=min(best,res.fun)
    return best
if __name__=="__main__":
    # sanity vs full: (0.7,.3,.3,.3) sign + : full eigen value -0.042 equals <v|F(uu)|v> = q/2
    print('check',2*0+minq([0.7,.3,.3,.3],1,restarts=20)/2)
    for n in [2,3,4]:
        for s in [1,-1]:
            row=[]
            for a in [0.5,0.6,0.7,0.8,0.9]:
                lo,hi=0.,1.
                for _ in range(18):
                    mid=(lo+hi)/2
                    if minq([a]+[mid]*(n-1),s,restarts=12)>-1e-11: lo=mid
                    else: hi=mid
                row.append(round(lo,4))
            print(n,s,row,flush=True)
