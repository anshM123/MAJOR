# maximise rho = sum_k s_k^2 S1(x_k y_k^dag)/S on rank-2 slice with fixed singular values (1,r)
import sys, torch
from s22lib import *
n=int(sys.argv[1]); nstart=int(sys.argv[2]); seed=int(sys.argv[3]); r=float(sys.argv[4]); obj=sys.argv[5] if len(sys.argv)>5 else 'rho'
d=3; D=d**n; torch.manual_seed(seed); singles=[(i,) for i in range(n)]
sv=torch.tensor([1.,r],dtype=torch.complex128)
def build(p):
    X,_=torch.linalg.qr(torch.complex(p[0],p[1])); Q,_=torch.linalg.qr(torch.complex(p[2],p[3]))
    return X,Q
def quant(X,Q):
    Y=Q*sv
    f0,s1,s2,_=stats(X,Y,n,d)
    rho=0
    for k in range(2):
        rho=rho+abs(sv[k])**2*sum(fvals(X[:,k:k+1],Q[:,k:k+1],n,d,singles))
    return f0,s1,s2,rho/f0
for st in range(nstart):
    p=torch.randn(4,D,2); p.requires_grad_(True)
    for lam in [None,30.,300.,3000.,3e4,3e5,3e6]:
        opt=torch.optim.LBFGS([p],max_iter=300,line_search_fn='strong_wolfe',tolerance_grad=1e-12,tolerance_change=1e-15)
        def closure():
            opt.zero_grad(); X,Q=build(p); f0,s1,s2,rho=quant(X,Q)
            o = rho if obj=='rho' else s1/f0
            loss=s2/f0 if lam is None else -(o-lam*s2/f0); loss.backward(); return loss
        opt.step(closure)
    with torch.no_grad():
        X,Q=build(p); f0,s1,s2,rho=quant(X,Q)
        print(st,'r=%g S1/S=%.6f rho=%.6f S2/S=%.1e'%(r,(s1/f0).item(),rho.item(),(s2/f0).item()),flush=True)
        torch.save(p.detach(),f'dr_{obj}_{n}_{r}_{seed}_{st}.pt')
