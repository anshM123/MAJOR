# adversarial strong split AMAH2(1) at d=3 with structured seeds (torch, uses agentAMAH2 core read-only)
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentAMAH2"); sys.path.insert(0,"/home/user/MAJOR/lemma/agentAMAH3d")
import numpy as np, torch
from core import zeta, Evec, vd, fA, fB
from lib import minimize, nuc
torch.set_default_dtype(torch.float64)
K=int(sys.argv[1]); starts=int(sys.argv[2]); rng=np.random.default_rng(int(sys.argv[3])); seed=sys.argv[4]
def DA2(u0,u): return 0.5*(vd(u0,u0).real*vd(u,u).real-vd(u0,u).abs()**2+fB(u0,u,u0,u).real-fA(u0,u,u0,u).real)
def DB2(u0,u): return 0.5*(vd(u0,u0).real*vd(u,u).real-vd(u0,u).abs()**2+fA(u0,u,u0,u).real-fB(u0,u,u0,u).real)
def f(x):
    c=lambda o: torch.complex(x[o:o+9],x[o+9:o+18]).reshape(3,3)
    u0=c(0); v0=c(18); Us=[c(36+18*k) for k in range(K)]; Vs=[c(36+18*K+18*k) for k in range(K)]
    nu=torch.sqrt(sum(vd(u,u).real for u in Us)); nv=torch.sqrt(sum(vd(v,v).real for v in Vs))
    u0=u0/torch.sqrt(vd(u0,u0).real); v0=v0/torch.sqrt(vd(v0,v0).real); Us=[u/nu for u in Us]; Vs=[v/nv for v in Vs]
    Z=[[zeta(u0,Us[k],v0,Vs[l]) for l in range(K)] for k in range(K)]
    lhs=sum(nuc(torch.stack([torch.stack([Z[k][l][s] for l in range(K)]) for k in range(K)])) for s in range(3))
    e0=Evec(u0[None],v0[None]); E1=Evec(torch.stack(Us),torch.stack(Vs))
    dA=torch.sqrt(sum(DA2(u0,u) for u in Us)*sum(DA2(v0,v) for v in Vs)+1e-30)
    dB=torch.sqrt(sum(DB2(u0,u) for u in Us)*sum(DB2(v0,v) for v in Vs)+1e-30)
    rhs=dA+dB+sum(torch.sqrt(e0[s]*E1[s]+1e-30) for s in range(3))
    return (rhs-lhs)/rhs
def pack(u0,v0,Us,Vs):
    return np.concatenate([np.concatenate([m.real.ravel(),m.imag.ravel()]) for m in [u0,v0]+Us+Vs])
C=lambda: rng.standard_normal((3,3))+1j*rng.standard_normal((3,3))
best=9
for s in range(starts):
    if seed=='bell': u0=np.eye(3)/np.sqrt(3); v0=np.eye(3)/np.sqrt(3)+0.01*C()
    elif seed=='prod': u0=np.zeros((3,3)); u0[0,0]=1; v0=np.zeros((3,3)); v0[1,1]=1; v0=v0+0.01*C()
    elif seed=='overlap': u0=C(); v0=u0+0.1*C()
    elif seed=='spect': a=C()[0]; b=C()[1]; u0=np.outer(a,b); v0=np.outer(a,C()[2])
    else: u0=C(); v0=C()
    Us=[C()*0.5+(u0 if seed=='near' else 0) for _ in range(K)]; Vs=[C()*0.5 for _ in range(K)]
    x0=pack(u0,v0,Us,Vs)+1e-3*rng.standard_normal(36+36*K)
    v,x=minimize(f,x0,iters=500); best=min(best,v)
print('split d=3 K',K,'seed',seed,'min rel slack %.3e'%best,flush=True)
