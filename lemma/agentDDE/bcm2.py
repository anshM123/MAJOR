"""Slice minimisation with options: rank (1 or 2), M, s, n.  usage: n M s starts rank"""
import numpy as np, sys, ddelib as L
from scipy.optimize import minimize
n=int(sys.argv[1]); M=int(sys.argv[2]); s=float(sys.argv[3]); starts=int(sys.argv[4]); rank=int(sys.argv[5])
sig=3*s-1; rng=np.random.default_rng(1000*n+10*M+int(100*s)+rank)
for st in range(starts):
    x=None
    for mu in [1,10,100,1e3,1e4]:
        g=np.array([(-sig)**k if k<=M else mu for k in range(n+1)]); a=L.coeffs_from_g(g,n)
        f,unp,nx=L.make_obj(n,a,rank=rank)
        if x is None: x=rng.standard_normal(nx)
        o=minimize(f,x,jac=True,method='L-BFGS-B',options={'maxiter':20000,'gtol':1e-11,'ftol':1e-15}); x=o.x
    U,V=unp(x); C=U@V.conj().T; C/=np.linalg.norm(C); P,t=L.click_law(C,n)
    r=(P*(-sig)**np.arange(n+1)).sum()
    print("n=%d M=%d s=%.3f rank=%d pen=%.6f r=%.6f P=%s p=%s"%(n,M,s,rank,o.fun,r,np.round(P,4),np.round([t[(i,)]/3 for i in range(n)],3)),flush=True)
