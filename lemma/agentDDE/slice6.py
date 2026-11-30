"""Rank-2 two-click slice at larger n: objective sum_{|J|<=2}(-s)^|J| t_J + mu sum_{|J|=3} t_J (exact r on the slice).
usage: n s starts"""
import numpy as np, sys, time, ddelib as L
from scipy.optimize import minimize
n=int(sys.argv[1]); s=float(sys.argv[2]); starts=int(sys.argv[3])
rng=np.random.default_rng(77+n)
for st in range(starts):
    x=None; t0=time.time()
    for mu in [1,10,100,1e3]:
        a=np.zeros(n+1); a[0]=1; a[1]=-s; a[2]=s*s; a[3]=mu
        f,unp,nx=L.make_obj(n,a)
        if x is None: x=rng.standard_normal(nx)
        o=minimize(f,x,jac=True,method='L-BFGS-B',options={'maxiter':4000,'gtol':1e-10,'ftol':1e-14}); x=o.x
    U,V=unp(x); C=U@V.conj().T; C/=np.linalg.norm(C)
    T=C.reshape([3]*2*n); t={J:np.real(np.vdot(L.ptr(T,J,n),L.ptr(T,J,n))) for J in L.subsets(n) if len(J)<=3}
    viol=sum(v for J,v in t.items() if len(J)==3)
    r=sum((-s)**len(J)*v for J,v in t.items() if len(J)<=2)
    P1=sum(v for J,v in t.items() if len(J)==1)/3; P2=sum(v for J,v in t.items() if len(J)==2)/9
    print("n=%d s=%.2f r=%.6f viol=%.2e S1=%.4f S2=%.4f time=%.0fs"%(n,s,r,viol,P1,P2,time.time()-t0),flush=True)
