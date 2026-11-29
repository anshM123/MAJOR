"""Real crossed Cauchy-Schwarz constant: c_k = sup over real X,Y of -q_k(XX^T,YY^T)/q_k(XY^T).
GHZ value: (1-2^-k-(-2)^-k)/(1+2^-k-(-2)^-k).  Also complex version (XX^dag, YY^dag) for comparison."""
import numpy as np, klib, sys
from scipy.optimize import minimize
def run(dims, cplx, rng, starts=8):
    m=int(np.prod(dims))
    def f(p):
        if cplx:
            X=p[:m]+1j*p[m:2*m]; Y=p[2*m:3*m]+1j*p[3*m:]
            num=np.real(np.vdot(np.outer(X,X.conj()),klib.Bmix(np.outer(Y,Y.conj()),dims)))
        else:
            X=p[:m]; Y=p[m:]
            num=np.sum(np.outer(X,X)*klib.Bmix(np.outer(Y,Y),dims))
        C=np.outer(X,Y.conj()); den=np.real(np.vdot(C,klib.Bmix(C,dims)))
        return num/den
    best=np.inf
    for s in range(starts):
        r=minimize(f,rng.standard_normal((4 if cplx else 2)*m),method='L-BFGS-B',options={'maxiter':5000,'ftol':1e-15,'gtol':1e-12})
        best=min(best,r.fun)
    return -best
rng=np.random.default_rng(2)
for k in range(1,int(sys.argv[1])+1):
    ghz=(1-2.**-k-(-2.)**-k)/(1+2.**-k-(-2.)**-k)
    out=[k, 'GHZ', ghz]
    for d in [2,3]:
        if d**k>300: continue
        out+=[f'real d={d}', run([d]*k,False,rng)]
    if 3**k<=81: out+=['cplx d=3',run([3]*k,True,rng)]
    print(*out,flush=True)
