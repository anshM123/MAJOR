# Mixed AH test: u1,v1 in H_A (x) C^r, cross term sum_k z_S(u0,u1_k,v0,v1_k), e1 -> Tr E(R x S)
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentLIFT")
import numpy as np, torch
from aht import *
torch.set_num_threads(1)
n=int(sys.argv[1]); r=int(sys.argv[2]); rng=np.random.default_rng(int(sys.argv[3])); starts=int(sys.argv[4]); D=3**n
def unpack(x):
    u0=cvec(x[:2*D]); v0=cvec(x[2*D:4*D])
    U=torch.complex(x[4*D:4*D+D*r],x[4*D+D*r:4*D+2*D*r]).reshape(D,r); U=U/torch.linalg.norm(U)
    o=4*D+2*D*r
    V=torch.complex(x[o:o+D*r],x[o+D*r:o+2*D*r]).reshape(D,r); V=V/torch.linalg.norm(V)
    return u0,v0,U,V
def parts(x):
    u0,v0,U,V=unpack(x)
    z=sum(sectors(Fvals(u0,V[:,k],U[:,k],v0,n),n) for k in range(r))[1:]
    e0=sectors(Fvals(u0,v0,u0,v0,n),n)[1:].sum().real
    e1=sum(sectors(Fvals(U[:,k],V[:,l],U[:,k],V[:,l],n),n)[1:].sum().real for k in range(r) for l in range(r))
    R=U@U.conj().T; S=V@V.conj().T
    a=1-torch.vdot(u0,R@u0).real; b=1-torch.vdot(v0,S@v0).real
    return z,e0,e1,a,b
def f(x):
    z,e0,e1,a,b=parts(x)
    rhs=t*torch.sqrt(torch.clamp(a*b,min=0)+1e-30)+torch.sqrt(torch.clamp(e0*e1,min=0)+1e-30)
    return (rhs-sabs(z).sum())
best=9
for s in range(starts):
    val,x=minimize(f,rng.standard_normal(4*D+4*D*r),iters=600)
    if val<best: best=val; bx=x
    print('start',s,'val %.3e'%val,flush=True)
z,e0,e1,a,b=parts(bx)
print('best',best,'e0',e0.item(),'e1',e1.item(),'a',a.item(),'b',b.item(),'|z|',np.abs(z.detach().numpy()))
