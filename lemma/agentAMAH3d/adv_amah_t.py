# adversarial AMAH2(t) (diagonal |z_S(k)| form, original definition) at d, K, t  (agentAMAH2 core, read-only)
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentAMAH2"); sys.path.insert(0,"/home/user/MAJOR/lemma/agentAMAH3d")
import numpy as np, torch
from core import amah_parts, amah_rhs, vd
from lib import minimize
d=int(sys.argv[1]); K=int(sys.argv[2]); t=float(sys.argv[3]); starts=int(sys.argv[4]); rng=np.random.default_rng(int(sys.argv[5])); n=d*d
def f(x):
    c=lambda o: torch.complex(x[o:o+n],x[o+n:o+2*n]).reshape(d,d)
    u0=c(0); v0=c(2*n); Us=torch.stack([c(4*n+2*n*k) for k in range(K)]); Vs=torch.stack([c(4*n+2*n*K+2*n*k) for k in range(K)])
    u0=u0/torch.sqrt(vd(u0,u0).real); v0=v0/torch.sqrt(vd(v0,v0).real)
    Us=Us/torch.sqrt((Us.abs()**2).sum()); Vs=Vs/torch.sqrt((Vs.abs()**2).sum())
    lhs,DU,DV,e0,E1=amah_parts(u0,v0,Us,Vs,t); rhs=amah_rhs(DU,DV,e0,E1,t)
    return (rhs-lhs)/rhs
best=9
for s in range(starts):
    v,x=minimize(f,rng.standard_normal(4*n+4*n*K),iters=500); best=min(best,v)
print('AMAH2(t) d=%d K=%d t=%.3f min rel slack %.3e'%(d,K,t,best),flush=True)
