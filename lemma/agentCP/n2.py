# n=2: every rank-2 corner contains an invertible traceless L (slice at n=2 is just Tr C=0). Minimise lambda_min(G).
import torch
from cplib import *
n=2
best=None
for st in range(20):
    torch.manual_seed(st)
    p=torch.randn(4,9,2,requires_grad=True)
    opt=torch.optim.LBFGS([p],max_iter=500,line_search_fn='strong_wolfe',tolerance_grad=1e-12,tolerance_change=1e-15)
    def cl():
        opt.zero_grad(); X=torch.complex(p[0],p[1]);Y=torch.complex(p[2],p[3])
        l=torch.linalg.eigvalsh(Gfast(X,Y,n))[0]; l.backward(); return l
    opt.step(cl)
    with torch.no_grad():
        X=orth(torch.complex(p[0],p[1]));Y=orth(torch.complex(p[2],p[3])); G=Gfast(X,Y,n,iso=False)
        e,V=torch.linalg.eigh(G); M=X.conj().T@Y  # Tr(X L Y^dag)=Tr(L Y^dag X)
        print(st,e.tolist())
        if best is None or e[0]<best[0]: best=(e[0].item(),X,Y)
torch.save(best,'n2best.pt')
