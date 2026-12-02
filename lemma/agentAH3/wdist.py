# check: ell_S(C) = sum_R (1-d)^{|S\R|} ||C_R||^2  (C_R: traceless exactly on R, identity-part on R^c)
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, itertools
from core import *
def comps(C,n,d):
    T=C.reshape((d,)*(2*n)); out={}
    for R in subsets(n):
        M=T.copy()
        for j in range(n):
            # project site j: identity part P0(M)=Tr_j(M) (x) 1/d ; traceless part 1-P0
            Mj=np.moveaxis(M,(j,n+j),(0,1))
            tr=np.einsum('ii...->...',Mj)
            P0=np.einsum('ij,...->ij...',np.eye(d)/d,tr)
            Mj=(Mj-P0) if j in R else P0
            M=np.moveaxis(Mj,(0,1),(j,n+j))
        out[R]=M
    return out
if __name__=='__main__':
    rng=np.random.default_rng(0)
    for n,d in [(3,2),(3,3),(2,3)]:
        X=[rc(rng,(d,)*n) for _ in range(2)]; Y=[rc(rng,(d,)*n) for _ in range(2)]
        C=sum(np.outer(X[k].reshape(-1),Y[k].reshape(-1).conj()) for k in range(2))
        cs=comps(C,n,d); cR={R:np.sum(abs(v)**2) for R,v in cs.items()}
        print(n,d,'recon err',np.abs(sum(cs.values()).reshape(C.shape)-C).max())
        ea=ell_all(X,Y)
        print('  max err ell formula',max(abs(ea[S]-sum((1-d)**len(set(S)-set(R))*cR[R] for R in cR)) for S in ea))
    # max (D^ABC)^2/D^2 over decomposable, d=2
    from scipy.optimize import minimize
    def f(p):
        x0=(p[:8]+1j*p[8:16]).reshape(2,2,2); x1=(p[16:24]+1j*p[24:]).reshape(2,2,2)
        Dc=Dcomp(x0,x1); return -Dc[(0,1,2)]/wedge2(x0,x1)
    best=max(-minimize(f,rng.standard_normal(32)).fun for _ in range(20)); print('max D^ABC^2/D^2 (d=2):',best)
