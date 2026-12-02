import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentLIFT")
import numpy as np, torch
from aht import *
from fractions import Fraction
def ah_parts(u0,u1,v0,v1,n):
    zs,e0,e1,DU2,DV2=quantities(u0,u1,v0,v1,n)
    return zs.abs().sum().item(), (t*torch.sqrt(DU2*DV2)+torch.sqrt(torch.clamp(e0*e1,min=0))).item()
# O1: anchor splitting. n=2, site c first. a=|0>, b=(g,s,0), alpha=|1>, beta=|0>
g=0.6; s=0.8
a=torch.tensor([1,0,0],dtype=CD); b=torch.tensor([g,s,0],dtype=CD)
al=(ket([0])+ket([1]))/np.sqrt(2); be=ket([0])
u0=torch.kron(a,al); v0=torch.kron(b,be); vsp=torch.kron(a,be); vor=torch.kron(torch.tensor([0,1,0],dtype=CD),be)
u1=v0.clone(); v1=v0.clone()
L,R=ah_parts(u0,u1,v0,v1,2)
Lsp=quantities(u0,u1,vsp,v1,2)[0].abs().sum().item(); Lor=quantities(u0,u1,vor,v1,2)[0].abs().sum().item()
print('O1 anchor splitting: true LHS %.6f RHS %.6f ; g*LHS_sp + s*LHS_or = %.6f'%(L,R,g*Lsp+s*Lor))
# O2: AMAH-split of coherent orthogonal part: u0=u1=|00>, v0=v1=|11> (site c first), c-overlap 0
u0=ket([0,0]); v0=ket([1,1]); L,R=ah_parts(u0,u0,v0,v0,2)
# slices: c-notin-S slice (u_a,v_b)=(|0>,|1>) on A, weight 1; c-in-S slice (u_q',v_p')=(|0>,|1>), weight t
def eA(x,y): return sectors(Fvals(x,y,x,y,1),1)[1:].sum().real.item()
def zA(x0,x1,y0,y1): return sectors(Fvals(x0,y1,x1,y0,1),1)[1:].abs().sum().item()
x=ket([0]); y=ket([1]); al=ket([0]); be=ket([1])
om=[1,t]; us=[x,x]; vs=[y,y]
Du=sum(om[k]*(1-abs(torch.vdot(al,us[k]).item())**2) for k in range(2)); Dv=sum(om[k]*(1-abs(torch.vdot(be,vs[k]).item())**2) for k in range(2))
Eh=sum(np.sqrt(om[k]*om[l])*eA(us[k],vs[l]) for k in range(2) for l in range(2))
eps=eA(al,be)
B=t*np.sqrt(Du*Dv)+np.sqrt(eps*Eh)+t*abs(torch.vdot(al,x).item())*abs(torch.vdot(y,be).item())
print('O2 AMAH-split on orthogonal site: true LHS %.6f RHS %.6f ; AMAH-split bound %.6f ; exact (1+sqrt t)*t+t = %.6f vs 16/9=%.6f'%(L,R,B,(1+np.sqrt(t))*t+t,16/9))
