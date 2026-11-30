# max |h| = |<B(xi1,eta1),B(xi2,eta2)>| on 2 qutrits, xi1 perp eta1, all unit; real or complex
import torch,sys
from cplib import *
real=sys.argv[1]=='real'
def h(p):
    v=p if real else torch.complex(p[0],p[1])
    v=v.to(CD)
    xi1,xi2,eta1,eta2=v
    eta1=eta1-torch.vdot(xi1,eta1)/torch.vdot(xi1,xi1)*xi1
    xi1,xi2,eta1,eta2=[a/a.norm() for a in (xi1,xi2,eta1,eta2)]
    K=Kten(torch.stack([xi1,xi2],1),torch.stack([eta1,eta2],1),2)
    return torch.vdot(K[:,0,0],K[:,1,1]),(xi1,xi2,eta1,eta2)
best=0
for st in range(20):
    torch.manual_seed(st); p=(torch.randn(4,9) if real else torch.randn(2,4,9)).requires_grad_(True)
    opt=torch.optim.LBFGS([p],max_iter=500,line_search_fn='strong_wolfe',tolerance_grad=1e-13,tolerance_change=1e-16)
    def cl():
        opt.zero_grad(); l=-h(p)[0].abs(); l.backward(); return l
    opt.step(cl)
    v=h(p)[0].abs().item()
    if v>best: best=v; torch.save(p.detach(),f'hmax_{sys.argv[1]}.pt')
print(sys.argv[1],'max |h| =',repr(best))
