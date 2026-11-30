"""Truncated-Bonferroni test: minimise E[(-sigma)^K 1_{K<=M}] over ALL rank-2 C (no slice constraint). usage n M s starts"""
import numpy as np, sys, ddelib as L
from scipy.optimize import minimize
n=int(sys.argv[1]); M=int(sys.argv[2]); s=float(sys.argv[3]); starts=int(sys.argv[4])
sig=3*s-1; rng=np.random.default_rng(5000+n*10+M)
g=np.array([(-sig)**k if k<=M else 0 for k in range(n+1)]); a=L.coeffs_from_g(g,n); f,unp,nx=L.make_obj(n,a)
for st in range(starts):
    o=minimize(f,rng.standard_normal(nx),jac=True,method='L-BFGS-B',options={'maxiter':20000,'gtol':1e-11,'ftol':1e-15})
    U,V=unp(o.x); C=U@V.conj().T; C/=np.linalg.norm(C); P,t=L.click_law(C,n)
    print("n=%d M=%d s=%.2f TB=%.6f r_full=%.6f P=%s"%(n,M,s,o.fun,(P*(-sig)**np.arange(n+1)).sum(),np.round(P,4)),flush=True)
