# Test S(n): ||W(E)||_op <= ||E||_1 for slice E of rank r (pair traces zero). penalty method. usage: n r seed nstart
import torch, sys, time
from g1lib import Wop, pair_pen
torch.set_default_dtype(torch.float64)
n,r,seed,ns=map(int,sys.argv[1:5]); torch.manual_seed(seed); Dm=3**n
for k in range(ns):
    P=torch.randn(4,Dm,r).requires_grad_(True); t0=time.time()
    def E_of(P):
        X=torch.complex(P[0],P[1]); Y=torch.complex(P[2],P[3]); E=X@Y.conj().T
        return E/torch.linalg.matrix_norm(E,'nuc')
    for lam in [1.,10.,1e2,1e3,1e4,1e5,1e6,1e7]:
        opt=torch.optim.LBFGS([P],max_iter=500,line_search_fn='strong_wolfe',tolerance_grad=1e-12,tolerance_change=1e-15)
        def cl():
            opt.zero_grad(); E=E_of(P); l=-torch.linalg.matrix_norm(Wop(E,n),2)+lam*pair_pen(E,n); l.backward(); return l
        opt.step(cl)
    with torch.no_grad():
        E=E_of(P); sv=torch.linalg.svdvals(Wop(E,n)); se=torch.linalg.svdvals(E)
    print('n',n,'r',r,k,'||W(E)|| %.6f'%sv[0],'slres %.1e'%pair_pen(E,n).item(),'sv(E)',se[:r+1].numpy().round(4),'%.0fs'%(time.time()-t0),flush=True)
