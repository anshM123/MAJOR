# FP1 at the Wootters-roof counterexample: u0 = |00>+|11>, u^1 = |10>-|01>, u^2 = -2|00>, u^3 = |10>+|01>
# (d_A=d_B=2). Adversarial over the v-side (v0, v^1..v^3) and over a scaling of the u-family.
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentAMAH2")
import numpy as np, torch
from core import minimize
torch.set_default_dtype(torch.float64)
rng=np.random.default_rng(5)
def dl(Y,Z): return torch.trace(Y)*torch.trace(Z)-torch.trace(Y@Z)
M=lambda a: torch.tensor(np.array(a,dtype=complex))
U0=M([[1,0],[0,1]]); Us=[M([[0,-1],[1,0]]),M([[-2,0],[0,0]]),M([[0,1],[1,0]])]
K=3
def parts(x):
    c=lambda o: torch.complex(x[o:o+4],x[o+4:o+8]).reshape(2,2)
    V0=c(0); Vs=[c(8+8*k) for k in range(K)]
    lhs=sum(torch.sqrt(dl(Us[k]@U0.conj().T,V0@Vs[k].conj().T).abs()**2+1e-30) for k in range(K))
    R=sum(u@u.conj().T for u in Us); S=sum(v@v.conj().T for v in Vs)
    E0=dl(U0@U0.conj().T,V0@V0.conj().T).real; E1=dl(R,S).real
    DU=sum(0.5*(dl(U0@U0.conj().T,u@u.conj().T)-dl(U0@u.conj().T,u@U0.conj().T)).real for u in Us)
    DV=sum(0.5*(dl(V0@V0.conj().T,v@v.conj().T)-dl(V0@v.conj().T,v@V0.conj().T)).real for v in Vs)
    return lhs, torch.sqrt(torch.clamp(DU*DV,min=0)+1e-30)+torch.sqrt(torch.clamp(E0*E1,min=0)+1e-30)
def f(x):
    l,r=parts(x); return (r-l)/r
best=9
for s in range(12):
    val,x=minimize(f,rng.standard_normal(8+8*K),iters=500); best=min(best,val)
print('FP1 with the roof-counterexample u-family: min rel slack over v-side = %.4f'%best)
