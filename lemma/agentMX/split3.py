# d=3: strong split AMAH2(1):  sum_S ||Z_S||_1 <= DA_U DA_V + DB_U DB_V + sqrt(e0(1) E1(1)),  Z_S[k,l]=zeta_S(u0,u^k,v0,v^l)
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentAMAH2")
import numpy as np, torch
from core import zeta, Evec, vd, fA, fB, minimize, CD
torch.set_default_dtype(torch.float64)
K=int(sys.argv[1]); starts=int(sys.argv[2]); rng=np.random.default_rng(int(sys.argv[3])); mode=sys.argv[4] if len(sys.argv)>4 else 'split'
def DA2(u0,u): return 0.5*(vd(u0,u0).real*vd(u,u).real-vd(u0,u).abs()**2+fB(u0,u,u0,u).real-fA(u0,u,u0,u).real)
def DB2(u0,u): return 0.5*(vd(u0,u0).real*vd(u,u).real-vd(u0,u).abs()**2+fA(u0,u,u0,u).real-fB(u0,u,u0,u).real)
def nuc(M): return torch.linalg.svdvals(M+1e-13*torch.eye(M.shape[0],dtype=M.dtype)).sum()
def f(x):
    c=lambda o: torch.complex(x[o:o+9],x[o+9:o+18]).reshape(3,3)
    u0=c(0); v0=c(18); Us=[c(36+18*k) for k in range(K)]; Vs=[c(36+18*K+18*k) for k in range(K)]
    Z=[[zeta(u0,Us[k],v0,Vs[l]) for l in range(K)] for k in range(K)]
    lhs=0
    for s in range(3):
        M=torch.stack([torch.stack([Z[k][l][s] for l in range(K)]) for k in range(K)])
        lhs=lhs+(nuc(M) if mode=='split' else sum(torch.sqrt(M[k,k].abs()**2+1e-30) for k in range(K)))
    e0=Evec(u0[None],v0[None]).sum(); E1=Evec(torch.stack(Us),torch.stack(Vs)).sum()
    dA=torch.sqrt(sum(DA2(u0,u) for u in Us)*sum(DA2(v0,v) for v in Vs)+1e-30)
    dB=torch.sqrt(sum(DB2(u0,u) for u in Us)*sum(DB2(v0,v) for v in Vs)+1e-30)
    rhs=dA+dB+torch.sqrt(e0*E1+1e-30)
    return (rhs-lhs)/rhs
best=9
for s in range(starts):
    v,x=minimize(f,rng.standard_normal(36+36*K),iters=600); best=min(best,v)
print(mode,'d=3 K',K,'min rel slack %.3e'%best,flush=True)
