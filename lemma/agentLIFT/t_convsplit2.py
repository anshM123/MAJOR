# product-at-c with overlap g: LHS <= (1-g) LHS_or + g LHS_sp ; test LHS_or<=RHS and LHS_sp<=RHS
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentLIFT")
import numpy as np, torch
from aht import *
torch.set_num_threads(1)
nA=int(sys.argv[1]); n=nA+1; DA=3**nA; D=3**n; rng=np.random.default_rng(int(sys.argv[2])); starts=int(sys.argv[3]); g=float(sys.argv[4]); which=sys.argv[5]; s=np.sqrt(1-g**2)
a=torch.tensor([1,0,0],dtype=CD); b=torch.tensor([g,s,0],dtype=CD)
def zA(x0,x1,y0,y1): return sectors(Fvals(x0,y1,x1,y0,nA),nA)  # index0 = empty-ish (mobius at empty = F(empty)*1)
def parts(x):
    al=cvec(x[:2*DA]); be=cvec(x[2*DA:4*DA]); u1=cvec(x[4*DA:4*DA+2*D]); v1=cvec(x[4*DA+2*D:4*DA+4*D])
    u0=torch.kron(a,al); v0=torch.kron(b,be)
    zs,e0,e1,DU2,DV2=quantities(u0,u1,v0,v1,n)
    rhs=t*torch.sqrt(DU2*DV2+1e-30)+torch.sqrt(torch.clamp(e0*e1,min=0)+1e-30)
    U=u1.reshape(3,DA); V=v1.reshape(3,DA)
    ua=a.conj()@U; vb=b.conj()@V
    zN=zA(al,ua,be,vb)               # includes empty sector at index 0 (value F_empty)
    zI=sum(zA(al,U[k],be,V[k]) for k in range(3))
    zc=t*sabs(zN[0:1]-g*zI[0:1]).sum()
    LHSor=(1+t)*sabs(zN[1:]).sum()+zc
    LHSsp=sabs(zN[1:]).sum()+t*sabs(zN[1:]-zI[1:]).sum()+zc
    return LHSor,LHSsp,rhs,sabs(zs).sum()
def f(x):
    lo,ls,r,l=parts(x); return ((r-lo) if which=="or" else (r-ls) if which=="sp" else (r-(1-g)*lo-g*ls))/r
best=9
for st in range(starts):
    val,x=minimize(f,rng.standard_normal(4*DA+4*D),iters=600)
    if val<best: best=val; bx=x
print('nA',nA,'g',g,which,'best rel slack %.4e'%best,[q.item() for q in parts(bx)],flush=True)
