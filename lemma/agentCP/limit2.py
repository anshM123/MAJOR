# limit corner U=span{e0 xi1, e1 xi2}, V=span{e1 eta1, e0 eta2}, xi,eta in C^9 (sites 1,2); constraint <eta1,xi1>=0
import torch
from cplib import *
n=3
def build(p):
    v=torch.complex(p[0],p[1])  # 4 x 9
    xi1,xi2,eta1,eta2=v
    eta1=eta1-torch.vdot(xi1,eta1)/torch.vdot(xi1,xi1)*xi1; eta2=eta2-torch.vdot(xi2,eta2)/torch.vdot(xi2,xi2)*xi2
    e0=torch.tensor([1,0,0],dtype=CD); e1=torch.tensor([0,1,0],dtype=CD)
    X=torch.stack([torch.kron(e0,xi1),torch.kron(e1,xi2)],1); Y=torch.stack([torch.kron(e1,eta1),torch.kron(e0,eta2)],1)
    return X,Y
best=1
for st in range(10):
    torch.manual_seed(st); p=torch.randn(2,4,9).requires_grad_(True)
    opt=torch.optim.LBFGS([p],max_iter=500,line_search_fn='strong_wolfe',tolerance_grad=1e-12,tolerance_change=1e-15)
    def cl():
        opt.zero_grad(); X,Y=build(p); l=torch.linalg.eigvalsh(Gfast(X,Y,n))[0]; l.backward(); return l
    opt.step(cl)
    with torch.no_grad():
        X,Y=build(p); e=torch.linalg.eigvalsh(Gfast(X,Y,n)); print(st,e.tolist())
        if e[0]<best: best=e[0]; torch.save(p.detach(),'limit2_best.pt')
