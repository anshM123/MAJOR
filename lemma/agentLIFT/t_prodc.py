# product-at-c anchors with overlap cc: u0=|0>(x)alpha, v0=(cc|0>+s|1>)(x)beta ; test AMAH-based bound B_c <= RHS
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentLIFT")
import numpy as np, torch
from aht import *
torch.set_num_threads(1)
nA=int(sys.argv[1]); n=nA+1; DA=3**nA; D=3**n; rng=np.random.default_rng(int(sys.argv[2])); starts=int(sys.argv[3]); cc=float(sys.argv[4]); s=np.sqrt(1-cc**2)
def eA(a,b): return sectors(Fvals(a,b,a,b,nA),nA)[1:].sum().real
def wed2(a,b): return torch.clamp(torch.vdot(a,a).real*torch.vdot(b,b).real-torch.vdot(a,b).abs()**2,min=0)
a=torch.tensor([1,0,0],dtype=CD); b=torch.tensor([cc,s,0],dtype=CD)
def parts(x):
    al=cvec(x[:2*DA]); be=cvec(x[2*DA:4*DA]); u1=cvec(x[4*DA:4*DA+2*D]); v1=cvec(x[4*DA+2*D:4*DA+4*D])
    u0=torch.kron(a,al); v0=torch.kron(b,be)
    zs,e0,e1,DU2,DV2=quantities(u0,u1,v0,v1,n)
    U=u1.reshape(3,DA); V=v1.reshape(3,DA)
    ua=U[0]; vb=cc*V[0]+s*V[1]; uq=s*U[0]-cc*U[1]; vp=V[1]; ur=U[2]; vr=V[2]
    us=[ua,uq,ur]; vs=[vb,vp,vr]; om=[1,t,t*cc]
    Du=sum(om[k]*wed2(al,us[k]) for k in range(3)); Dv=sum(om[k]*wed2(be,vs[k]) for k in range(3))
    Eh=sum(np.sqrt(om[k]*om[l])*eA(us[k],vs[l]) for k in range(3) for l in range(3))
    eps=eA(al,be)
    B=t*torch.sqrt(Du*Dv+1e-30)+torch.sqrt(torch.clamp(eps*Eh,min=0)+1e-30)+t*torch.vdot(al,uq).abs()*torch.vdot(vp,be).abs()+t*cc*torch.vdot(al,ur).abs()*torch.vdot(vr,be).abs()
    rhs=t*torch.sqrt(DU2*DV2+1e-30)+torch.sqrt(torch.clamp(e0*e1,min=0)+1e-30)
    return B,rhs,sabs(zs).sum()
def f(x):
    B,rhs,l=parts(x); return (rhs-B)/rhs
best=9
for st in range(starts):
    val,x=minimize(f,rng.standard_normal(4*DA+4*D),iters=600)
    if val<best: best=val; bx=x
print('nA',nA,'c',cc,'best (rhs-B)/rhs %.4e'%best,[q.item() for q in parts(bx)],flush=True)
