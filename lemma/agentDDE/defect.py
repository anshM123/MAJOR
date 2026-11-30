"""h-defect complementary-sector class: ran in span of words with <=h letters in {1,2} (defects from |0>^n),
co-ran in span of words with <=h letters equal 0 (defects from R^n, R=span{1,2}). Tr_J C = 0 for |J|>2h exactly.
Minimise E[(-sigma)^K] at s.  usage: n h s starts"""
import numpy as np, sys, itertools, ddelib as L
from scipy.optimize import minimize
n=int(sys.argv[1]); h=int(sys.argv[2]); s=float(sys.argv[3]); starts=int(sys.argv[4])
words=list(itertools.product(range(3),repeat=n))
idx=lambda w: int(np.ravel_multi_index(w,(3,)*n))
A=[idx(w) for w in words if sum(1 for c in w if c!=0)<=h]
B=[idx(w) for w in words if sum(1 for c in w if c==0)<=h]
D=3**n; M=min(2*h,n)
a=np.array([(-s)**k if k<=M else 0.0 for k in range(n+1)])   # terms |J|>2h vanish identically
dA,dB=len(A),len(B); print("dims",dA,dB,flush=True)
def unpack(x):
    z=x[:4*dA].reshape(dA,2,2); Uc=z[...,0]+1j*z[...,1]
    z=x[4*dA:].reshape(dB,2,2); Vc=z[...,0]+1j*z[...,1]
    U=np.zeros((D,2),complex); V=np.zeros((D,2),complex); U[A]=Uc; V[B]=Vc; return U,V
def f(x):
    U,V=unpack(x); C=U@V.conj().T
    P=L.Phi_a(C,n,a); n2=np.real(np.vdot(C,C)); r=np.real(np.vdot(C,P))/n2
    G=2*(P-r*C)/n2; gU=(G@V)[A]; gV=(G.conj().T@U)[B]
    return r,np.concatenate([np.stack([gU.real,gU.imag],-1).reshape(-1),np.stack([gV.real,gV.imag],-1).reshape(-1)])
rng=np.random.default_rng(n*10+h)
for st in range(starts):
    o=minimize(f,rng.standard_normal(4*(dA+dB)),jac=True,method='L-BFGS-B',options={'maxiter':20000,'gtol':1e-10,'ftol':1e-14})
    U,V=unpack(o.x); C=U@V.conj().T; C/=np.linalg.norm(C); P,t=L.click_law(C,n)
    print("n=%d h=%d s=%.2f r=%.6f P=%s p=%s"%(n,h,s,o.fun,np.round(P,4),np.round([t[(i,)]/3 for i in range(n)],3)),flush=True)
