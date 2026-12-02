# AMAH on swapped products: u1_1=v1_2=p, u1_2=v1_1=p' (products), anchors free
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentLIFT")
import numpy as np, torch
from aht import *
torch.set_num_threads(1)
n=int(sys.argv[1]); rng=np.random.default_rng(int(sys.argv[2])); starts=int(sys.argv[3]); D=3**n
def prodvec(y):
    out=torch.ones(1,dtype=CD)
    for j in range(n):
        out=torch.kron(out,cvec(y[6*j:6*j+6]))
    return out
def parts(x):
    u0=cvec(x[:2*D]); v0=cvec(x[2*D:4*D]); p=prodvec(x[4*D:4*D+6*n]); pp=prodvec(x[4*D+6*n:4*D+12*n])
    s=torch.tensor(0.7071067811865476,dtype=CD); c=s
    U=[c*p,s*pp]; V=[c*pp,s*p]
    zabs=sum(sabs(sectors(Fvals(u0,V[k],U[k],v0,n),n)[1:]).sum() for k in range(2))
    e0=sectors(Fvals(u0,v0,u0,v0,n),n)[1:].sum().real
    e1=sum(sectors(Fvals(U[k],V[l],U[k],V[l],n),n)[1:].sum().real for k in range(2) for l in range(2))
    a=sum(torch.vdot(U[k],U[k]).real-torch.vdot(u0,U[k]).abs()**2 for k in range(2))
    b=sum(torch.vdot(V[k],V[k]).real-torch.vdot(v0,V[k]).abs()**2 for k in range(2))
    return zabs,e0,e1,a,b
def f(x):
    zabs,e0,e1,a,b=parts(x)
    rhs=t*torch.sqrt(torch.clamp(a*b,min=0)+1e-30)+torch.sqrt(torch.clamp(e0*e1,min=0)+1e-30)
    return (rhs-zabs)/rhs
best=9
for s in range(starts):
    val,x=minimize(f,rng.standard_normal(4*D+12*n+1),iters=600)
    if val<best: best=val; bx=x
    print('start',s,'rel %.3e'%val,flush=True)
print('best',best,[q.item() for q in parts(bx)])
