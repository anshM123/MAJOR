"""Is a Hessian zero mode tangent to the equality set?  Start at C0 + t*Cdot(v) (exactly rank 2),
minimise f + penalty*slice on V by LBFGS; report distance moved / t  (-> 0 iff v tangent to E)."""
import numpy as np, torch, sys, itertools
from loclib import *
from points import *
from run3 import zero_modes
torch.set_default_dtype(torch.float64)
def torch_f(X,Y,n):
    C=X@Y.conj().T; T=C.reshape((3,)*(2*n)); S=torch.sum(torch.abs(C)**2)
    S1=0; pen=0
    for i in range(n):
        S1=S1+torch.sum(torch.abs(torch.diagonal(T,dim1=i,dim2=i+n).sum(-1))**2)
    for i,j in itertools.combinations(range(n),2):
        t=torch.diagonal(torch.diagonal(T,dim1=j,dim2=j+n).sum(-1),dim1=i,dim2=i+n-1).sum(-1)
        pen=pen+torch.sum(torch.abs(t)**2)
    return 2*S-S1,pen,C
def descend(X,Y,n,iters=400):
    p=torch.tensor(np.stack([X.real,X.imag,Y.real,Y.imag]),requires_grad=True)
    for lam in [1e4,1e6,1e8]:
        opt=torch.optim.LBFGS([p],max_iter=iters,line_search_fn='strong_wolfe',tolerance_grad=1e-15,tolerance_change=1e-18)
        def cl():
            opt.zero_grad(); f,pen,C=torch_f(torch.complex(p[0],p[1]),torch.complex(p[2],p[3]),n); l=f+lam*pen; l.backward(); return l
        opt.step(cl)
    with torch.no_grad():
        f,pen,C=torch_f(torch.complex(p[0],p[1]),torch.complex(p[2],p[3]),n)
    return C.numpy(),float(f),float(pen)
