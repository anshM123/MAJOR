# maximisers of |<x(x)b, Gamma (a(x)y)>|, Gamma = 2 (x)(I-F/2) - I ; report product structure of x,b,a,y
import torch, sys, itertools, numpy as np
from lamtest import form
torch.set_default_dtype(torch.float64)
n=int(sys.argv[1]); torch.manual_seed(int(sys.argv[2])); lam=[1.]+[2*(-.5)**k for k in range(1,n+1)]
def sched(v,n):  # max over cuts i|rest of second Schmidt coefficient^2 (0 = product across every single-site cut)
    out=[]
    for i in range(n):
        M=torch.movedim(v.reshape((3,)*n),i,0).reshape(3,-1); s=torch.linalg.svdvals(M); out.append((1-s[0]**2).item())
    return np.round(out,3)
for k in range(int(sys.argv[3])):
    P=torch.randn(8,3**n).requires_grad_(True)
    opt=torch.optim.LBFGS([P],max_iter=3000,line_search_fn='strong_wolfe',tolerance_grad=1e-13,tolerance_change=1e-16)
    def vecs():
        v=[torch.complex(P[2*i],P[2*i+1]) for i in range(4)]; return [w/w.norm() for w in v]
    def cl():
        opt.zero_grad(); l=-form(*vecs(),lam,n).abs(); l.backward(); return l
    opt.step(cl); opt.step(cl)
    with torch.no_grad():
        x,b,a,y=vecs(); val=form(x,b,a,y,lam,n)
        print(k,'val %.10f'%val.abs(), 'arg %.3f'%np.angle(complex(val)),'| <x,a> %.3f <b,y> %.3f <x,y> %.3f <b,a> %.3f'%(abs(torch.vdot(x,a)),abs(torch.vdot(b,y)),abs(torch.vdot(x,y)),abs(torch.vdot(b,a))),
              '| ent x',sched(x,n),'b',sched(b,n),'a',sched(a,n),'y',sched(y,n),flush=True)
