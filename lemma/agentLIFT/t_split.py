# product-at-c: test  c*LHS_sp + s*LHS_or <= t D_U D_V + sqrt(e0 e1)  (true frame RHS)
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentLIFT")
import numpy as np, torch
from aht import *
torch.set_num_threads(1)
nA=int(sys.argv[1]); n=nA+1; DA=3**nA; D=3**n; rng=np.random.default_rng(int(sys.argv[2])); starts=int(sys.argv[3]); cc=float(sys.argv[4]); s=np.sqrt(1-cc**2)
e0v=torch.tensor([1,0,0],dtype=CD); e1v=torch.tensor([0,1,0],dtype=CD)
def parts(x):
    al=cvec(x[:2*DA]); be=cvec(x[2*DA:4*DA]); u1=cvec(x[4*DA:4*DA+2*D]); v1=cvec(x[4*DA+2*D:4*DA+4*D])
    u0=torch.kron(e0v,al); vsp=torch.kron(e0v,be); vor=torch.kron(e1v,be); v0=cc*vsp+s*vor
    zs,e0,e1,DU2,DV2=quantities(u0,u1,v0,v1,n)
    zsp=quantities(u0,u1,vsp,v1,n)[0]; zor=quantities(u0,u1,vor,v1,n)[0]
    split=cc*sabs(zsp).sum()+s*sabs(zor).sum()
    rhs=t*torch.sqrt(DU2*DV2+1e-30)+torch.sqrt(torch.clamp(e0*e1,min=0)+1e-30)
    return split,rhs,sabs(zs).sum()
def f(x):
    a,b,c=parts(x); return (b-a)/b
best=9
for st in range(starts):
    val,x=minimize(f,rng.standard_normal(4*DA+4*D),iters=600)
    if val<best: best=val; bx=x
print('nA',nA,'c',cc,'best (rhs-split)/rhs %.4e'%best,[q.item() for q in parts(bx)],flush=True)
