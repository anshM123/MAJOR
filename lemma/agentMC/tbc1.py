"""Robust single-click test TBC_1(c): minimise r_s(C) + c*sigma^2*P(K>=2) over ALL rank-2 C (no slice). usage: n s c starts"""
import numpy as np, sys, ddelib as L
from scipy.optimize import minimize
n=int(sys.argv[1]); s=float(sys.argv[2]); c=float(sys.argv[3]); starts=int(sys.argv[4])
sig=3*s-1; rng=np.random.default_rng(77+n)
g=np.array([(-sig)**k + (c*sig**2 if k>=2 else 0) for k in range(n+1)]); a=L.coeffs_from_g(g,n); f,unp,nx=L.make_obj(n,a)
for st in range(starts):
    o=minimize(f,rng.standard_normal(nx),jac=True,method='L-BFGS-B',options={'maxiter':20000,'gtol':1e-11,'ftol':1e-15})
    U,V=unp(o.x); C=U@V.conj().T; C/=np.linalg.norm(C); P,t=L.click_law(C,n)
    r=(P*(-sig)**np.arange(n+1)).sum(); tail=P[2:].sum()
    print("n=%d s=%.2f c=%.2f obj=%.6f r=%.6f P(K>=2)=%.4f ratio r/(sig^2 P>=2)=%s P=%s"%(n,s,c,o.fun,r,tail,("%.3f"%(r/(sig**2*tail)) if tail>1e-9 else "inf"),np.round(P,4)),flush=True)
