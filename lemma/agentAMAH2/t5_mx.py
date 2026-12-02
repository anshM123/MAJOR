# (MX): family-P1 at the maximally entangled normal form (d_A=d_B=2, u0=v0=(|00>+|11>)/sqrt2), W=adj(V):
#   sum_k |<W_k,U_k>| <= sqrt(sum ||U_k0||^2) sqrt(sum ||W_k0||^2) + sqrt(2 sum_{kl} ||W_l U_k||^2)
# (a) check equivalence with FP1 formulas (t4) ; (b) adversarial
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentAMAH2")
import numpy as np, torch
from core import minimize
torch.set_default_dtype(torch.float64)
K=int(sys.argv[1]); starts=int(sys.argv[2]); rng=np.random.default_rng(int(sys.argv[3]))
I2=torch.eye(2,dtype=torch.complex128)
def tl(X): return X-torch.trace(X)/2*I2
def adj(X): return torch.trace(X)*I2-X
def dl(Y,Z): return torch.trace(Y)*torch.trace(Z)-torch.trace(Y@Z)
# (a) equivalence check vs FP1 definition with u0=v0=w
w=I2/np.sqrt(2)
Us=[torch.tensor(rng.standard_normal((2,2))+1j*rng.standard_normal((2,2))) for _ in range(K)]
Vs=[torch.tensor(rng.standard_normal((2,2))+1j*rng.standard_normal((2,2))) for _ in range(K)]
lhs1=sum(dl(U@w.conj().T,w@V.conj().T).abs() for U,V in zip(Us,Vs))
R=sum(U@U.conj().T for U in Us); S=sum(V@V.conj().T for V in Vs)
E0=dl(w@w.conj().T,w@w.conj().T).real; E1=dl(R,S).real
DU=sum(0.5*(dl(w@w.conj().T,U@U.conj().T)-dl(w@U.conj().T,U@w.conj().T)).real for U in Us)
DV=sum(0.5*(dl(w@w.conj().T,V@V.conj().T)-dl(w@V.conj().T,V@w.conj().T)).real for V in Vs)
rhs1=torch.sqrt(DU*DV)+torch.sqrt(E0*E1)
Ws=[adj(V) for V in Vs]
lhs2=sum(torch.vdot(W.reshape(-1),U.reshape(-1)).abs() for U,W in zip(Us,Ws))
rhs2=torch.sqrt(sum((tl(U).abs()**2).sum() for U in Us)*sum((tl(W).abs()**2).sum() for W in Ws))+torch.sqrt(2*sum(((W@U).abs()**2).sum() for U in Us for W in Ws))
print('equivalence: 2*lhs1 vs lhs2',2*lhs1.item(),lhs2.item(),' 2*rhs1 vs rhs2',2*rhs1.item(),rhs2.item())
def f(x):
    c=lambda o: torch.complex(x[o:o+4],x[o+4:o+8]).reshape(2,2)
    Us=[c(8*k) for k in range(K)]; Ws=[c(8*K+8*k) for k in range(K)]
    lhs=sum(torch.sqrt(torch.vdot(W.reshape(-1),U.reshape(-1)).abs()**2+1e-30) for U,W in zip(Us,Ws))
    rhs=torch.sqrt(sum((tl(U).abs()**2).sum() for U in Us)*sum((tl(W).abs()**2).sum() for W in Ws)+1e-30)+torch.sqrt(2*sum(((W@U).abs()**2).sum() for U in Us for W in Ws)+1e-30)
    return (rhs-lhs)/rhs
best=9
for s in range(starts):
    val,x=minimize(f,rng.standard_normal(16*K),iters=500); best=min(best,val)
print('MX K',K,'min rel slack %.3e'%best)
