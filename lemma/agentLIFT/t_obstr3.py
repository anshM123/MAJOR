import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentLIFT")
import numpy as np, torch
from aht import *
torch.set_num_threads(1)
nA=2; n=3; DA=9
p=ket([0,0]); pp=ket([1,1]); e0=torch.tensor([1,0,0],dtype=CD); e1=torch.tensor([0,1,0],dtype=CD)
u1=(torch.kron(e0,p)+torch.kron(e1,pp))/np.sqrt(2); v1=(torch.kron(e0,pp)+torch.kron(e1,p))/np.sqrt(2)
U=u1.reshape(3,DA); V=v1.reshape(3,DA)
def eA(a,b): return sectors(Fvals(a,b,a,b,nA),nA)[1:].sum().real
def D(a,b): return torch.sqrt(torch.clamp(torch.vdot(a,a).real*torch.vdot(b,b).real-torch.vdot(a,b).abs()**2,min=0)+1e-30)
def parts(x):
    al=cvec(x[:2*DA]); be=cvec(x[2*DA:4*DA]); u0=torch.kron(e0,al); v0=torch.kron(e0,be)
    zs,E0,E1,DU2,DV2=quantities(u0,u1,v0,v1,n)
    rhs=t*torch.sqrt(DU2*DV2)+torch.sqrt(torch.clamp(E0*E1,min=0))
    eps=eA(al,be)
    T=t*D(al,U[0])*D(be,V[0])+torch.sqrt(eps*eA(U[0],V[0]))+t*(torch.vdot(al,U[1]).abs()*torch.vdot(V[1],be).abs()+t*D(al,U[1])*D(be,V[1])+torch.sqrt(eps*eA(U[1],V[1])))
    return T,rhs,sabs(zs).sum()
def f(x):
    T,r,l=parts(x); return -(T-r)/r
best=9
rng=np.random.default_rng(0)
for s in range(10):
    v,x=minimize(f,rng.standard_normal(4*DA),iters=400)
    if v<best: best=v; bx=x
T,r,l=parts(bx)
print('O3 slice-wise AH bound T=%.5f  true RHS=%.5f  true LHS=%.5f  (T-RHS)/RHS=%.4f'%(T.item(),r.item(),l.item(),-best))
al=cvec(bx[:2*DA]).detach(); be=cvec(bx[2*DA:4*DA]).detach()
print('anchor overlaps with p,pp: |<al,p>|,|<al,pp>|',abs(torch.vdot(al,p)).item(),abs(torch.vdot(al,pp)).item(),' |<be,p>|,|<be,pp>|',abs(torch.vdot(be,p)).item(),abs(torch.vdot(be,pp)).item())
