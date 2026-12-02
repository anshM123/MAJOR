"""Scalar GS_4 in different gauges, evaluated on MIXED states phi on 4 sites + L (rank r): min over phi of
   sum_X g_X Tr phi_X^2.  Gauges (X subsets of sites u L):
   A: sum_{k<l} f(kl) - 3 sum_i f(iL) + 6 f(L)
   B: sum_{k<l} f(kl) - 3 sum_i f(jkl) + 6 f(L)      [f(iL)->f(complement sites)]
   C: sum_{k<l} f(kl) - 3 sum_i f(iL) + 6 f(1234)
   D: sum_{i<j} f(ijL) - 3 sum_i f(iL) + 6 f(L)      [all-L form]"""
import sys; sys.path.insert(0,'.')
import numpy as np, torch, itertools
from scipy.optimize import minimize
torch.set_default_dtype(torch.float64)
n=4; d=int(sys.argv[1]) if len(sys.argv)>1 else 2; rank=int(sys.argv[2]) if len(sys.argv)>2 else 2
dims=[d]*n+[2]; N=n+1; D=int(np.prod(dims)); Lx=n
def pur(V,X):
    r=V.shape[1]; T=V.reshape(dims+[r]); X=list(X); rest=[j for j in range(N) if j not in X]
    M=T.permute(*(X+rest+[N])).reshape(int(np.prod([dims[j] for j in X])) if X else 1,-1)
    G=M@M.conj().T if M.shape[0]<=M.shape[1] else M.conj().T@M
    return (G.abs()**2).sum()
pairs=list(itertools.combinations(range(n),2))
def gauge(V,name):
    f=lambda X: pur(V,X)
    if name=='A': return sum(f([k,l]) for k,l in pairs)-3*sum(f([i,Lx]) for i in range(n))+6*f([Lx])
    if name=='B': return sum(f([k,l]) for k,l in pairs)-3*sum(f([j for j in range(n) if j!=i]) for i in range(n))+6*f([Lx])
    if name=='C': return sum(f([k,l]) for k,l in pairs)-3*sum(f([i,Lx]) for i in range(n))+6*f(list(range(n)))
    if name=='D': return sum(f([i,j,Lx]) for i,j in pairs)-3*sum(f([i,Lx]) for i in range(n))+6*f([Lx])
rng=np.random.default_rng(0)
for name in 'ABCD':
    best=1e9
    for s in range(8):
        x0=rng.standard_normal(2*D*rank)
        def fun(x):
            xt=torch.tensor(x,requires_grad=True); V=torch.complex(xt[:D*rank],xt[D*rank:]).reshape(D,rank)
            V=V/torch.sqrt((V.abs()**2).sum()); v=gauge(V,name); v.backward(); return v.item(),xt.grad.numpy()
        r=minimize(fun,x0,jac=True,method='L-BFGS-B',options={'maxiter':2000}); best=min(best,r.fun)
    print(f'gauge {name} d={d} rank={rank}: min = {best:.4e}',flush=True)
