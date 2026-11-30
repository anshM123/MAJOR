# TF' test: maximise (S2 - S1)/||E||^2 (= 3(H2-H1)/||E||^2) over rank-2 E on the 2-slice (S3 penalty)
import sys, torch, itertools
from s22lib import *
n=int(sys.argv[1]); nstart=int(sys.argv[2]); seed=int(sys.argv[3]); d=3; D=d**n
torch.manual_seed(seed)
P1=[(i,) for i in range(n)]; P2=list(itertools.combinations(range(n),2)); P3=list(itertools.combinations(range(n),3))
for st in range(nstart):
    p=torch.randn(4,D,2); p.requires_grad_(True)
    for lam in [3.,30.,300.,3000.,3e4,3e5]:
        opt=torch.optim.LBFGS([p],max_iter=300,line_search_fn='strong_wolfe',tolerance_grad=1e-12,tolerance_change=1e-15)
        def closure():
            opt.zero_grad(); X=torch.complex(p[0],p[1]);Y=torch.complex(p[2],p[3])
            f0=fvals(X,Y,n,d,[()])[0]; s1=sum(fvals(X,Y,n,d,P1)); s2=sum(fvals(X,Y,n,d,P2))
            s3=sum(fvals(X,Y,n,d,P3)) if n>=3 else 0*f0
            loss=-((s2-s1)-lam*s3)/f0; loss.backward(); return loss
        opt.step(closure)
    with torch.no_grad():
        X=torch.complex(p[0],p[1]);Y=torch.complex(p[2],p[3])
        f0=fvals(X,Y,n,d,[()])[0]; s1=sum(fvals(X,Y,n,d,P1)); s2=sum(fvals(X,Y,n,d,P2)); s3=sum(fvals(X,Y,n,d,P3)) if n>=3 else 0*f0
        print(st,'(S2-S1)/S=%.6f S1/S=%.4f S2/S=%.4f S3/S=%.1e'%(((s2-s1)/f0).item(),(s1/f0).item(),(s2/f0).item(),(s3/f0).item()),flush=True)
