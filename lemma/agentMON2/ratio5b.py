import sys; sys.path.insert(0,'.')
import numpy as np, torch, itertools, math
from advgs import patterns
from scipy.optimize import minimize
torch.set_default_dtype(torch.float64)
n,d=5,2; D=32; rng=np.random.default_rng(3); best=(0,None)
for s in range(12):
    x0=rng.standard_normal(4*D)
    def f(x):
        xt=torch.tensor(x,requires_grad=True); V=torch.complex(xt[:2*D],xt[2*D:]).reshape(D,2)
        P=patterns(V,n,d); val=-P[5]/(P[2]+100*(P[3]+P[4])); val.backward(); return val.item(),xt.grad.numpy()
    r=minimize(f,x0,jac=True,method='L-BFGS-B',options={'maxiter':5000})
    if -r.fun>best[0]: best=(-r.fun,r.x)
x=best[1]; V=torch.complex(torch.tensor(x[:2*D]),torch.tensor(x[2*D:])).reshape(D,2)
P=patterns(V,n,d); print('ratio',best[0],'P',(P/P.sum()).numpy().round(5))
# Dicke pair candidates
def dicke(n,k):
    v=np.zeros(2**n)
    for S in itertools.combinations(range(n),k):
        v[sum(1<<(n-1-j) for j in S)]=1
    return v/np.linalg.norm(v)
for (k,l) in [(0,5),(1,4),(2,3),(1,2),(0,3),(1,3)]:
    for wts in [(0.5,0.5)]:
        V=torch.tensor(np.stack([dicke(n,k)*np.sqrt(wts[0]),dicke(n,l)*np.sqrt(wts[1])],1)+0j)
        P=patterns(V,n,d).numpy(); print('Dicke',k,l,'P',(P/P.sum()).round(5),'P5/P2',P[5]/P[2] if P[2]>0 else None)
