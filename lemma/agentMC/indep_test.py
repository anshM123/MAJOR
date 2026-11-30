"""Test of Thm 1 (independent-set reduction, uses SC) at n=4: C rank 2, Tr_J C = 0 for |J|>=3 and for J in {01},{23}
(pair graph within the 4-cycle 02,03,12,13: bipartite, A={0,1} independent).  Minimise
 (i)  2 P0 - P(T={0}) - P(T={1})          (Thm 1 says >= 0)
 (ii) r_{2/5}                               (Thm 1 says >= sigma^2 = 0.04 since chi_f = 2)
with penalty mu * sum_forbidden t_J.  usage: starts"""
import numpy as np, sys, itertools, ddelib as L
from scipy.optimize import minimize
n=4; d=3; D=d**n; rank=2; starts=int(sys.argv[1]) if len(sys.argv)>1 else 3
subs=list(L.subsets(n)); forb=[J for J in subs if len(J)>=3]+[(0,1),(2,3)]
def coef_target(which):
    c={J:0.0 for J in subs}
    if which=='indep':
        # P0 = sum_J (-1/3)^|J| t_J ; P(T={i}) = sum_{J∋i} (-1)^{|J|-1} 3^{-|J|} t_J
        for J in subs:
            c[J]+=2*(-1/3)**len(J)
            for i in (0,1):
                if i in J: c[J]-=(-1)**(len(J)-1)*3.0**(-len(J))
    else:
        s=0.4
        for J in subs: c[J]=(-s)**len(J)
    return c
def make(c):
    def f(x):
        z=x.reshape(2,D,rank,2); U=z[0,...,0]+1j*z[0,...,1]; V=z[1,...,0]+1j*z[1,...,1]
        C=U@V.conj().T; T=C.reshape([d]*2*n); P=np.zeros_like(T)
        for J,cj in c.items():
            if cj!=0: P=P+cj*L.embed(L.ptr(T,J,n),J,n)
        P=P.reshape(C.shape); n2=np.real(np.vdot(C,C)); val=np.real(np.vdot(C,P))/n2
        G=2*(P-val*C)/n2; gU=G@V; gV=G.conj().T@U
        g=np.concatenate([np.stack([gU.real,gU.imag],-1).reshape(-1),np.stack([gV.real,gV.imag],-1).reshape(-1)])
        return val,g
    return f
rng=np.random.default_rng(21)
for which in ('indep','r'):
    base=coef_target(which)
    for st in range(starts):
        x=rng.standard_normal(4*D*rank)
        for mu in (1,10,100,1e3,1e4,1e5):
            c=dict(base)
            for J in forb: c[J]=c.get(J,0)+mu
            o=minimize(make(c),x,jac=True,method='L-BFGS-B',options={'maxiter':20000,'gtol':1e-12,'ftol':1e-15}); x=o.x
        z=x.reshape(2,D,rank,2); C=(z[0,...,0]+1j*z[0,...,1])@(z[1,...,0]+1j*z[1,...,1]).conj().T; C/=np.linalg.norm(C)
        Pk,t=L.click_law(C,n); viol=sum(t[J] for J in forb)
        val=sum(base[J]*t[J] for J in subs)
        print(f"{which}: start {st}: value={val:+.6f}  forbidden-trace mass={viol:.1e}  law={np.round(Pk,4)}",flush=True)
