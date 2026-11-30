# Conjecture L test: max ||W(D)||_op over rank-one D = x y^dag on the slice (pair traces zero).  usage: wsearch.py n ns seed
import torch, sys, time
from g1lib import *
n=int(sys.argv[1]); ns=int(sys.argv[2]); seed=int(sys.argv[3]); torch.manual_seed(seed); Dm=3**n
for k in range(ns):
    P=torch.randn(4,Dm).requires_grad_(True); t0=time.time()
    for lam in [1.,10.,1e2,1e3,1e4,1e5,1e6,1e7]:
        opt=torch.optim.LBFGS([P],max_iter=600,line_search_fn='strong_wolfe',tolerance_grad=1e-12,tolerance_change=1e-15)
        def closure():
            opt.zero_grad(); x=torch.complex(P[0],P[1]); y=torch.complex(P[2],P[3]); x=x/x.norm(); y=y/y.norm()
            D=torch.outer(x,y.conj()); loss=-torch.linalg.matrix_norm(Wop(D,n),2)+lam*pair_pen(D,n); loss.backward(); return loss
        opt.step(closure)
    with torch.no_grad():
        x=torch.complex(P[0],P[1]); y=torch.complex(P[2],P[3]); x=x/x.norm(); y=y/y.norm(); D=torch.outer(x,y.conj())
        sv=torch.linalg.svdvals(Wop(D,n))
    print(k,'n',n,'||W(D)||op %.6f next sv %.4f %.4f beta %.4f slres %.1e (%.0fs)'%(sv[0],sv[1],sv[2],Dform(D,D,n).real.item(),pair_pen(D,n).item(),time.time()-t0),flush=True)
    torch.save(dict(x=x,y=y),'pts/w_n%d_%d_%d.pt'%(n,seed,k))
