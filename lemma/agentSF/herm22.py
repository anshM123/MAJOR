# penalty search: maximise S1/||H||^2 over Hermitian H = PP^dag - NN^dag (signature <= (p,q)) on slice
import sys, torch, numpy as np
from s22lib import *
n=int(sys.argv[1]); d=int(sys.argv[2]); nstart=int(sys.argv[3]); seed=int(sys.argv[4])
pp=int(sys.argv[5]) if len(sys.argv)>5 else 2; qq=int(sys.argv[6]) if len(sys.argv)>6 else 2
torch.manual_seed(seed); D=d**n; best=-1
for s in range(nstart):
    p=torch.randn(2,D,pp+qq); p.requires_grad_(True)
    for lam in [3.,30.,300.,3000.,3e4,3e5]:
        opt=torch.optim.LBFGS([p],max_iter=300,line_search_fn='strong_wolfe',tolerance_grad=1e-12,tolerance_change=1e-15)
        def closure():
            opt.zero_grad()
            X=torch.complex(p[0],p[1]); sgn=torch.tensor([1.]*pp+[-1.]*qq,dtype=torch.complex128)
            Y=X*sgn
            f0,s1,s2,_=stats(X,Y,n,d)
            loss=-(s1-lam*s2)/f0; loss.backward(); return loss
        opt.step(closure)
    with torch.no_grad():
        X=torch.complex(p[0],p[1]); sgn=torch.tensor([1.]*pp+[-1.]*qq,dtype=torch.complex128); Y=X*sgn
        f0,s1,s2,f1=stats(X,Y,n,d)
        ev=torch.linalg.eigvalsh(X@Y.conj().T)
        val=(s1/f0).item(); print(s,val,(s2/f0).item(),[round(e,3) for e in ev[[0,1,2,-3,-2,-1]].tolist()],flush=True)
        if (s2/f0).item()<1e-6: best=max(best,val)
print('BEST',best)
