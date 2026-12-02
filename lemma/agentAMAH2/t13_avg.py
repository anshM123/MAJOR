# Random-phase averaging of AH_2 gives AMAH_2 up to the factor K/m_K, m_K = E|sum_k e^{i phi_k}|.
# Check: (i) m_K by Monte Carlo/quadrature; (ii) the chain on random data:
#   E_omega,omega' [ sum_S |z_S(u(w),v(w'))| ] >= sum_S E[c_S z_S] = (m_K/K) * AMAH-LHS
#   E[t D(w) D'(w')] <= t sqrt(sum D_k^2) sqrt(sum D'_k^2),  E sqrt(e0 e(w,w')) <= sqrt(e0 sum_kl e_kl)
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentAMAH2")
import numpy as np, torch
from core import *
rng=np.random.default_rng(11); t=2/3; w=torch.tensor([t,t,t*t])
N=200000
for K in [1,2,3,4,9]:
    ph=rng.uniform(0,2*np.pi,(N,K)); print('K',K,'m_K ~ %.4f'%np.abs(np.exp(1j*ph).sum(1)).mean(),' K/m_K ~ %.4f'%(K/np.abs(np.exp(1j*ph).sum(1)).mean()), ' sqrt K = %.4f'%np.sqrt(K))
T=lambda m: torch.tensor(m,dtype=CD)
r=lambda: T(rng.standard_normal((3,3))+1j*rng.standard_normal((3,3)))
K=3; u0,v0=r(),r(); Us=torch.stack([r() for _ in range(K)]); Vs=torch.stack([r() for _ in range(K)])
Z=torch.stack([w*zeta(u0,Us[k],v0,Vs[k]) for k in range(K)])     # (K,3)
th=torch.exp(-1j*torch.angle(Z))                                    # aligning phases theta_{S,k}
lhsA=Z.abs().sum().item()
M=4000; accL=0; accC=0; accD=0; accE=0
e0=(w*Evec(u0[None],v0[None])).sum().item()
for i in range(M):
    om=torch.exp(1j*torch.tensor(rng.uniform(0,2*np.pi,K))); om2=torch.exp(1j*torch.tensor(rng.uniform(0,2*np.pi,K)))
    u=(om[:,None,None]*Us).sum(0); v=(om2[:,None,None]*Vs).sum(0)
    z=w*zeta(u0,u,v0,v)
    accL+=z.abs().sum().item()
    Y=(th*(om.conj()*om2)[:,None]).sum(0)          # per sector S
    cS=Y/Y.abs()
    accC+=(cS*z).sum().real.item()
    accD+=t*np.sqrt(wedge2sum(u0,u[None]).item()*wedge2sum(v0,v[None]).item())
    accE+=np.sqrt(e0*(w*Evec(u[None],v[None])).sum().item())
lhs,DU,DV,e0t,E1=amah_parts(u0,v0,Us,Vs,t)
mK=np.abs(np.exp(1j*rng.uniform(0,2*np.pi,(N,K))).sum(1)).mean()
print('E sum|z| %.4f >= E Re sum c_S z_S %.4f ~ (m_K/K)*AMAH-LHS %.4f'%(accL/M,accC/M,mK/K*lhsA))
print('E tDD %.4f <= %.4f ;  E sqrt(e0 e) %.4f <= %.4f'%(accD/M,t*np.sqrt(DU.item()*DV.item()),accE/M,np.sqrt(e0*E1.item())))
