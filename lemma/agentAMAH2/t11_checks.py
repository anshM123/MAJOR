# Checks of the PROVED reduction steps (agentAMAH2):
#  (1) affinity: for fixed (family, alpha, beta, phases), Q_t/t is affine in t
#  (2) DA^2+DB^2 = ||u0^u||^2 per member (so family D splits)
#  (3) pair compression of family-P1 at d_A=3 (zeta_A, E^A, DA^2 split over the 3 A-planes)
#  (4) FP1 d_B-reduction: columns of u^k outside supp_B(u0) do not enter zeta_A and only increase RHS
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentAMAH2")
import numpy as np, torch
from core import *
rng=np.random.default_rng(7)
T=lambda m: torch.tensor(m,dtype=CD)
r=lambda: T(rng.standard_normal((3,3))+1j*rng.standard_normal((3,3)))
K=3; u0,v0=r(),r(); Us=torch.stack([r() for _ in range(K)]); Vs=torch.stack([r() for _ in range(K)])
# (1)
al,be=0.7,1.3; th=torch.tensor(np.exp(1j*rng.uniform(0,2*np.pi,(K,3))))
def Qt(t):
    w=torch.tensor([t,t,t*t])
    e0=(w*Evec(u0[None],v0[None])).sum().real; E1=(w*Evec(Us,Vs)).sum().real
    cr=sum((w*th[k]*zeta(u0,Us[k],v0,Vs[k])).sum().real for k in range(K))
    D=torch.sqrt(wedge2sum(u0,Us)*wedge2sum(v0,Vs))
    return (al**2*e0+be**2*E1-2*al*be*cr+2*al*be*t*D)/t
ts=np.linspace(0.1,1.0,7); vals=np.array([Qt(t).item() for t in ts])
p=np.polyfit(ts,vals,1); print('(1) max deviation of Q_t/t from affine fit:',np.abs(np.polyval(p,ts)-vals).max())
# (2)
def DA2(u0,u): return 0.5*(vd(u0,u0).real*vd(u,u).real-vd(u0,u).abs()**2+fB(u0,u,u0,u).real-fA(u0,u,u0,u).real)
def DB2(u0,u): return 0.5*(vd(u0,u0).real*vd(u,u).real-vd(u0,u).abs()**2+fA(u0,u,u0,u).real-fB(u0,u,u0,u).real)
print('(2) DA^2+DB^2-||u0^u||^2 :',max(abs((DA2(u0,u)+DB2(u0,u)-(vd(u0,u0).real*vd(u,u).real-vd(u0,u).abs()**2)).item()) for u in Us))
# (3) pair compression: P_ij projects site A onto span(e_i,e_j)
def comp(M,i,j):
    P=torch.zeros(3,3,dtype=CD); P[i,i]=1; P[j,j]=1; return P@M
pairs=[(0,1),(0,2),(1,2)]
err=0
for k in range(K):
    z=zeta(u0,Us[k],v0,Vs[k])[0]
    zs=sum(zeta(comp(u0,i,j),comp(Us[k],i,j),comp(v0,i,j),comp(Vs[k],i,j))[0] for i,j in pairs)
    err=max(err,abs((z-zs).item()))
    d=DA2(u0,Us[k]); ds=sum(DA2(comp(u0,i,j),comp(Us[k],i,j)) for i,j in pairs); err=max(err,abs((d-ds).item()))
E=Evec(Us,Vs)[0]; Es=sum(Evec(torch.stack([comp(u,i,j) for u in Us]),torch.stack([comp(v,i,j) for v in Vs]))[0] for i,j in pairs)
err=max(err,abs((E-Es).item())); print('(3) pair-compression identities, max error:',err)
# (4) d_B reduction: make u0 supported on B-columns {0,1}; add column-2 parts to family
u0b=u0.clone(); u0b[:,2]=0; v0b=v0.clone(); v0b[:,2]=0
Uc=Us.clone(); Uc[:,:,2]=0; Vc=Vs.clone(); Vc[:,:,2]=0
zf=[zeta(u0b,Us[k],v0b,Vs[k])[0] for k in range(K)]; zc=[zeta(u0b,Uc[k],v0b,Vc[k])[0] for k in range(K)]
print('(4) zeta_A unchanged when dropping off-support B-columns:',max(abs((a-b).item()) for a,b in zip(zf,zc)))
print('    RHS pieces full vs dropped: DA_U^2 %.4f >= %.4f, DA_V^2 %.4f >= %.4f, E^A %.4f >= %.4f'%(
  sum(DA2(u0b,u) for u in Us),sum(DA2(u0b,u) for u in Uc),sum(DA2(v0b,v) for v in Vs),sum(DA2(v0b,v) for v in Vc),
  Evec(Us,Vs)[0],Evec(Uc,Vc)[0]))
