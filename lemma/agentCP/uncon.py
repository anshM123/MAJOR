# unconstrained min lambda_min(G) over all rank-2 corners at n
import torch,sys
from cplib import *
n=int(sys.argv[1]); ns=int(sys.argv[2])
for st in range(ns):
    torch.manual_seed(st)
    p=torch.randn(4,3**n,2,requires_grad=True)
    opt=torch.optim.LBFGS([p],max_iter=1000,line_search_fn='strong_wolfe',tolerance_grad=1e-12,tolerance_change=1e-15)
    def cl():
        opt.zero_grad(); X=torch.complex(p[0],p[1]);Y=torch.complex(p[2],p[3])
        l=torch.linalg.eigvalsh(Gfast(X,Y,n))[0]; l.backward(); return l
    opt.step(cl)
    with torch.no_grad():
        X=orth(torch.complex(p[0],p[1]));Y=orth(torch.complex(p[2],p[3])); G=Gfast(X,Y,n,iso=False)
        e=torch.linalg.eigvalsh(G); print(st,e.tolist(),flush=True)
        torch.save((X,Y),f'unc_{n}_{st}.pt')
