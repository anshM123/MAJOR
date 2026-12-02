# (1) (MX) is FP1 at u0=v0=I/sqrt2 (times 2), with W=adj V.  (2) FP1 at u0=v0=Lam (any Lam) equals FP1 at u0=v0=I for the
#     family (Lam^-1 U_k, Lam^-1 V_k) up to the common factor |det Lam|^2  (GL(2)_A covariance) -> equivalent to (MX).
#  (3) FP1 at u0=I, v0=Lam (lam0!=lam1) is NOT reducible this way: U0^-1 V0 is not prop. to a unitary.
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentMX")
import numpy as np
from fp1_nf import fp1, adj, tl
rng=np.random.default_rng(11); R=lambda: rng.standard_normal((2,2))+1j*rng.standard_normal((2,2))
e1=e2=0
for t in range(50):
    K=rng.integers(1,5); Us=[R() for _ in range(K)]; Vs=[R() for _ in range(K)]; w=np.eye(2)/np.sqrt(2)
    l,d,e,_=fp1(w,w,Us,Vs); Ws=[adj(V) for V in Vs]
    lm=sum(abs(np.vdot(W,U)) for W,U in zip(Ws,Us))
    dm=np.sqrt(sum(np.linalg.norm(tl(U))**2 for U in Us)*sum(np.linalg.norm(tl(W))**2 for W in Ws))
    em=np.sqrt(2*sum(np.linalg.norm(W@U)**2 for W in Ws for U in Us))
    e1=max(e1,abs(2*l-lm)/lm,abs(2*d-dm)/dm,abs(2*e-em)/em)
    Lam=np.diag(rng.uniform(0.1,2,2)); Li=np.linalg.inv(Lam)
    a=fp1(Lam,Lam,Us,Vs); b=fp1(np.eye(2),np.eye(2),[Li@U for U in Us],[Li@V for V in Vs]); c=np.linalg.det(Lam)**2
    e2=max(e2,abs(a[0]-c*b[0])/a[0],abs(a[1]-c*b[1])/a[1],abs(a[2]-c*b[2])/a[2])
print('(1) MX vs 2*FP1(I/sqrt2) max rel err',e1,'  (2) FP1(Lam,Lam) vs |detLam|^2 FP1(I,I) max rel err',e2)
