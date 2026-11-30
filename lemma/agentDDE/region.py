"""Support function of the click-law region {(P1,P2)} on the M=2 slice (penalty on K>2): max cos(th)P1+sin(th)P2."""
import numpy as np, sys, ddelib as L
from scipy.optimize import minimize
n=int(sys.argv[1]); starts=int(sys.argv[2]); M=2
rng=np.random.default_rng(7+n)
ths=np.linspace(0,2*np.pi,25)[:-1]
for th in ths:
    best=None
    for st in range(starts):
        x=None
        for mu in [1,10,100,1e3,1e4]:
            g=np.array([0,-np.cos(th),-np.sin(th)]+[mu]*(n-2))[:n+1]
            a=L.coeffs_from_g(g,n); f,unp,nx=L.make_obj(n,a)
            if x is None: x=rng.standard_normal(nx)
            o=minimize(f,x,jac=True,method='L-BFGS-B',options={'maxiter':20000,'gtol':1e-11,'ftol':1e-15}); x=o.x
        U,V=unp(x); C=U@V.conj().T; C/=np.linalg.norm(C); P,t=L.click_law(C,n)
        if best is None or o.fun<best[0]: best=(o.fun,P)
    P=best[1]
    print("n=%d th=%.3f h=%.6f P=%s"%(n,th,-best[0],np.round(P,5)),flush=True)
