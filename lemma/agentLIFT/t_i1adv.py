import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentLIFT")
import numpy as np, torch
from aht import CD, cvec, minimize
torch.set_num_threads(1)
d=3; rng=np.random.default_rng(1)
def parts(x):
    u0=cvec(x[:2*d]); w=cvec(x[2*d:4*d]); w=w-torch.vdot(u0,w)*u0; w=w/torch.linalg.vector_norm(w); th=0.05+1.5*torch.sigmoid(x[-1]); v0=torch.cos(th)*u0+torch.sin(th)*w
    U=torch.complex(x[4*d:4*d+9],x[4*d+9:4*d+18]).reshape(3,3); V=torch.complex(x[4*d+18:4*d+27],x[4*d+27:4*d+36]).reshape(3,3)
    R=U@U.conj().T; S=V@V.conj().T
    c=torch.vdot(u0,v0); s=torch.sqrt(1-c.abs()**2+1e-30)
    e2=(v0-c*u0)/s; beta=(u0-c.conj()*v0)/s
    P3=torch.eye(d,dtype=CD)-torch.outer(u0,u0.conj())-torch.outer(e2,e2.conj())
    I1=torch.sqrt(torch.vdot(e2,S@e2).real*torch.vdot(beta,R@beta).real+1e-30)+c.abs()*torch.sqrt(torch.trace(P3@S).real*torch.trace(P3@R).real+1e-30)
    Pu=torch.eye(d,dtype=CD)-torch.outer(u0,u0.conj()); Pv=torch.eye(d,dtype=CD)-torch.outer(v0,v0.conj())
    W=torch.sqrt(torch.clamp(torch.trace(R).real*torch.trace(S).real-torch.trace(R@S).real,min=0)+1e-30)
    rhs=torch.sqrt(torch.trace(R@Pu).real*torch.trace(S@Pv).real+1e-30)+s*W
    return I1,rhs
def f(x):
    a,b=parts(x); return (b-a)/(b+1e-12)
best=9
for st in range(40):
    v,x=minimize(f,rng.standard_normal(4*d+37),iters=500); best=min(best,v)
print('min (rhs-I1)/rhs',best)
