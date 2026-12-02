# OSL for AMAH: anchors u0=|0>a0+|1>a1, v0=|2>beta (site c first), family (u1^k,v1^k); check derived bound <= AMAH RHS
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentLIFT")
import numpy as np, torch
from aht import *
torch.set_num_threads(1)
nA=int(sys.argv[1]); n=nA+1; DA=3**nA; D=3**n; r=int(sys.argv[2]); rng=np.random.default_rng(int(sys.argv[3])); starts=int(sys.argv[4])
def eA(a,b): return sectors(Fvals(a,b,a,b,nA),nA)[1:].sum().real
def w2(a,b): return torch.clamp(torch.vdot(a,a).real*torch.vdot(b,b).real-torch.vdot(a,b).abs()**2,min=0)
def parts(x):
    al=cvec(x[:4*DA]).reshape(2,DA); be=cvec(x[4*DA:6*DA])
    u0=torch.cat([al.reshape(-1),torch.zeros(DA,dtype=CD)]); v0=torch.cat([torch.zeros(2*DA,dtype=CD),be])
    o=6*DA
    U=torch.complex(x[o:o+D*r],x[o+D*r:o+2*D*r]).reshape(r,D); o+=2*D*r
    V=torch.complex(x[o:o+D*r],x[o+D*r:o+2*D*r]).reshape(r,D)
    U=U/torch.linalg.norm(U); V=V/torch.linalg.norm(V)
    # true AMAH quantities
    lhs=sum(sabs(sectors(Fvals(u0,V[k],U[k],v0,n),n)[1:]).sum() for k in range(r))
    e0=sectors(Fvals(u0,v0,u0,v0,n),n)[1:].sum().real
    E1=sum(sectors(Fvals(U[k],V[l],U[k],V[l],n),n)[1:].sum().real for k in range(r) for l in range(r))
    DU=sum(w2(u0,U[k]) for k in range(r)); DV=sum(w2(v0,V[k]) for k in range(r))
    rhs=t*torch.sqrt(DU*DV+1e-30)+torch.sqrt(torch.clamp(e0*E1,min=0)+1e-30)
    # derived bound: (1+t)[t sqrt(sum Delta_k^2) sqrt(sum Delta'_k^2) + sqrt(eps0 * sum_kl eps1(k,l))] + t sum_k |a_k||b_k|
    Us=U.reshape(r,3,DA); Vs=V.reshape(r,3,DA)
    Dl=sum(w2(al.reshape(-1),Us[k,:2].reshape(-1)) for k in range(r)); Dlp=sum(w2(be,Vs[k,2]) for k in range(r))
    eps0=eA(al[0],be)+eA(al[1],be)
    eps1=sum(eA(Us[k,i],Vs[l,2]) for k in range(r) for l in range(r) for i in range(2))
    ab=sum(torch.vdot(al.reshape(-1),Us[k,:2].reshape(-1)).abs()*torch.vdot(Vs[k,2],be).abs() for k in range(r))
    bound=(1+t)*(t*torch.sqrt(Dl*Dlp+1e-30)+torch.sqrt(torch.clamp(eps0*eps1,min=0)+1e-30))+t*ab
    return lhs,bound,rhs
def f(x):
    l,b,rh=parts(x); return (rh-b)/rh
best=9
for s in range(starts):
    val,x=minimize(f,rng.standard_normal(6*DA+4*D*r),iters=600)
    if val<best: best=val; bx=x
print('nA',nA,'r',r,'best (rhs-bound)/rhs',best,[q.item() for q in parts(bx)])
