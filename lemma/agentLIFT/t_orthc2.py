# Orthogonal-at-c lifting: site c = first site; v0 = |2> (x) v0', u0 in span{|0>,|1>} (x) H_A
# Check: (1+t)[t D D' + sqrt(eps0 eps1)] + t|a||b| <= t D_U D_V + sqrt(e0 e1)   (bound from AH^inert_{n-1})
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentLIFT")
import numpy as np, torch
from aht import *
torch.set_num_threads(1)
nA=int(sys.argv[1]); n=nA+1; DA=3**nA; D=3**n; rng=np.random.default_rng(int(sys.argv[2])); starts=int(sys.argv[3]); th=float(sys.argv[4])
def inert_e(a,b):  # a,b in C^K (x) H_A (K=3 rows), energy with inert ancilla: sum_{ij} e(a_i,b_j)
    return sum(sectors(Fvals(a[i],b[j],a[i],b[j],nA),nA)[1:].sum().real for i in range(a.shape[0]) for j in range(b.shape[0]))
def parts(x):
    u0=cvec(x[:2*D]).reshape(3,DA).clone(); u0=torch.stack([u0[0],u0[1],0*u0[2]]); u0=u0/torch.linalg.norm(u0)
    v0p=cvec(x[2*D:2*D+2*DA]); v0=torch.stack([0*v0p,0*v0p,v0p])
    u0f=u0.reshape(-1); v0f=v0.reshape(-1)
    g=cvec(x[2*D+2*DA:4*D+2*DA]); g=g-torch.vdot(u0f,g)*u0f; g=g/torch.linalg.vector_norm(g); u1=(np.cos(th)*u0f+np.sin(th)*g).reshape(3,DA)
    h=cvec(x[4*D+2*DA:6*D+2*DA]); h=h-torch.vdot(v0f,h)*v0f; h=h/torch.linalg.vector_norm(h); v1=(np.cos(th)*v0f+np.sin(th)*h).reshape(3,DA)
    zs,e0,e1,DU2,DV2=quantities(u0.reshape(-1),u1.reshape(-1),v0.reshape(-1),v1.reshape(-1),n)
    U0=u0[:2]; U1=u1[:2]; v12=v1[2]
    eps0=inert_e(U0,v0p[None]); eps1=inert_e(U1,v12[None])
    a=torch.vdot(U0.reshape(-1),U1.reshape(-1)); b=torch.vdot(v12,v0p)
    Dd=torch.sqrt(torch.clamp(torch.vdot(U1.reshape(-1),U1.reshape(-1)).real-a.abs()**2,min=0)+1e-30)
    Dp=torch.sqrt(torch.clamp(torch.vdot(v12,v12).real-b.abs()**2,min=0)+1e-30)
    bound=(1+t)*(t*Dd*Dp+torch.sqrt(torch.clamp(eps0*eps1,min=0)+1e-30))+t*a.abs()*b.abs()
    rhs=t*torch.sqrt(DU2*DV2+1e-30)+torch.sqrt(torch.clamp(e0*e1,min=0)+1e-30)
    return bound,rhs,sabs(zs).sum()
def f(x):
    bound,rhs,lhs=parts(x); return (rhs-bound)/rhs
best=9
for s in range(starts):
    val,x=minimize(f,rng.standard_normal(6*D+2*DA),iters=600)
    if val<best: best=val; bx=x
    print('start',s,'%.3e'%val,flush=True)
print('nA',nA,'best (rhs-bound)/rhs',best,[q.item() for q in parts(bx)])
