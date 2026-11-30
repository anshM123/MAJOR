"""Bounded-click EP test: minimise E[(-sigma)^K] over rank-2 C subject to K<=M (penalty mu on K>M, continuation)."""
import numpy as np, sys, ddelib as L
from scipy.optimize import minimize
n=int(sys.argv[1]); M=int(sys.argv[2]); s=float(sys.argv[3]); starts=int(sys.argv[4]); real = len(sys.argv)>5 and sys.argv[5]=='real'
sig=3*s-1
rng=np.random.default_rng(100*n+10*M+int(100*s))
best=None
for st in range(starts):
    x=None
    for mu in [1,10,100,1e3,1e4]:
        g=np.array([(-sig)**k if k<=M else mu for k in range(n+1)])
        a=L.coeffs_from_g(g,n)
        f,unp,nx=L.make_obj(n,a,real=real)
        if x is None: x=rng.standard_normal(nx)
        o=minimize(f,x,jac=True,method='L-BFGS-B',options={'maxiter':20000,'gtol':1e-11,'ftol':1e-15})
        x=o.x
    U,V=unp(x); C=U@V.conj().T; C/=np.linalg.norm(C)
    P,t=L.click_law(C,n)
    r=(P*(-sig)**np.arange(n+1)).sum()
    ps=[t[(i,)]/3 for i in range(n)]
    print("n=%d M=%d s=%.3f start=%d pen=%.3e r_true=%.7f P=%s p_i=%s"%(n,M,s,st,o.fun,r,np.round(P,5),np.round(ps,4)),flush=True)
    if best is None or o.fun<best[0]: best=(o.fun,C)
np.save("bc_n%d_M%d_s%.2f.npy"%(n,M,s),best[1])
