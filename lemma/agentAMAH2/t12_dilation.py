# Illustrations for the dilation question.
# (a) AMAH LHS vs the best coherent (MAH-type) LHS  max_theta sum_S |sum_k theta_k z_S(k)|
#     (any inert-ancilla dilation / superposition frame yields S-independent coefficients, hence at most MAH-type)
# (b) swapped family u^1=v^2=p, u^2=v^1=q (products): per-member AH cannot give AMAH since
#     (sum_k sqrt(e_kk))^2 > sum_kl e_kl, yet AMAH holds.
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentAMAH2")
import numpy as np, torch
from core import *
from scipy.optimize import minimize as smin
t=2/3; w=torch.tensor([t,t,t*t]); rng=np.random.default_rng(3)
T=lambda m: torch.tensor(m,dtype=CD)
r=lambda: T(rng.standard_normal((3,3))+1j*rng.standard_normal((3,3)))
def nrm(m): return m/torch.sqrt(vd(m,m).real)
print('(a) K=3 random families: AMAH-LHS, best coherent LHS, AMAH-RHS')
for trial in range(4):
    u0,v0=nrm(r()),nrm(r()); K=3; Us=torch.stack([r() for _ in range(K)]); Vs=torch.stack([r() for _ in range(K)])
    Z=torch.stack([w*zeta(u0,Us[k],v0,Vs[k]) for k in range(K)]).numpy()  # (K,3)
    am=np.abs(Z).sum()
    coh=lambda ph: -np.abs((np.exp(1j*np.concatenate([[0],ph]))[:,None]*Z).sum(0)).sum()
    best=min(smin(coh,rng.uniform(0,6.3,K-1),method='Nelder-Mead').fun for _ in range(10))
    lhs,DU,DV,e0,E1=amah_parts(u0,v0,Us,Vs,t); rhs=amah_rhs(DU,DV,e0,E1,t).item()
    print('   %.4f  %.4f  %.4f'%(am,-best,rhs))
# (b)
a=np.array([1,0,0]); b=np.array([0,1,0]); c=np.array([0.6,0.8j,0])
p=T(np.outer(a,c)); q=T(np.outer(b,a))
best=(9,None)
for trial in range(300):
    u0,v0=nrm(r()),nrm(r())
    Us=torch.stack([p,q]); Vs=torch.stack([q,p])
    ekk=[(w*Evec(Us[k][None],Vs[k][None])).sum().item() for k in range(2)]
    E1=(w*Evec(Us,Vs)).sum().item()
    lhs,DU,DV,e0,_=amah_parts(u0,v0,Us,Vs,t); rhs=amah_rhs(DU,DV,e0,torch.tensor(E1),t).item()
    perk=sum(t*np.sqrt(max(wedge2sum(u0,Us[k][None]).item()*wedge2sum(v0,Vs[k][None]).item(),0))+np.sqrt(e0.item()*ekk[k]) for k in range(2))
    if (rhs-lhs.item())/rhs<best[0]: best=((rhs-lhs.item())/rhs,(lhs.item(),rhs,perk,ekk,E1))
print('(b) swapped products: e_11,e_22 =',np.round(best[1][3],4),' sum_kl e_kl =',round(best[1][4],4),
      ' (sum sqrt e_kk)^2 =',round(sum(np.sqrt(best[1][3]))**2,4))
print('    tightest of 300 random anchors: AMAH lhs %.4f <= rhs %.4f ; sum of per-member AH bounds %.4f'%best[1][:3])
