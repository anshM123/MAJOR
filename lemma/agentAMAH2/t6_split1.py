# "split" family endpoint at t=1 (family analogue of GSL'):
#   sum_k sum_S |zeta_S(k)| <= DA_U DA_V + DB_U DB_V + sqrt(e0(1) * E1(1))
# where DA_U^2 = sum_k DA(u0,u^k)^2 etc.  (implies AMAH_2(1) since DA^2+DB^2 = D^2)
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentAMAH2")
import numpy as np, torch
from core import *
K=int(sys.argv[1]); starts=int(sys.argv[2]); rng=np.random.default_rng(int(sys.argv[3]))
d=3; D=d*d
def nrm(m): return m/torch.sqrt(vd(m,m).real)
def DA2(u0,u): return 0.5*(vd(u0,u0).real*vd(u,u).real-vd(u0,u).abs()**2+fB(u0,u,u0,u).real-fA(u0,u,u0,u).real)
def DB2(u0,u): return 0.5*(vd(u0,u0).real*vd(u,u).real-vd(u0,u).abs()**2+fA(u0,u,u0,u).real-fB(u0,u,u0,u).real)
w=torch.tensor([1.,1.,1.])
def parts(x):
    u0=nrm(cm(x[:2*D],d)); v0=nrm(cm(x[2*D:4*D],d)); o=4*D
    Us=torch.stack([cm(x[o+2*D*k:o+2*D*(k+1)],d) for k in range(K)]); o+=2*D*K
    Vs=torch.stack([cm(x[o+2*D*k:o+2*D*(k+1)],d) for k in range(K)])
    lhs=sum(sabs(zeta(u0,Us[k],v0,Vs[k])).sum() for k in range(K))
    e0=(w*Evec(u0[None],v0[None])).sum(); E1=(w*Evec(Us,Vs)).sum()
    a=sum(DA2(u0,u) for u in Us); b=sum(DA2(v0,v) for v in Vs)
    c=sum(DB2(u0,u) for u in Us); dd=sum(DB2(v0,v) for v in Vs)
    rhs=torch.sqrt(torch.clamp(a*b,min=0)+1e-30)+torch.sqrt(torch.clamp(c*dd,min=0)+1e-30)+torch.sqrt(torch.clamp(e0*E1,min=0)+1e-30)
    return lhs,rhs
def f(x):
    l,r=parts(x); return (r-l)/r
best=9
for s in range(starts):
    val,x=minimize(f,rng.standard_normal(4*D+4*D*K),iters=500); best=min(best,val)
print('split AMAH2(1) K',K,'min rel slack %.3e'%best)
