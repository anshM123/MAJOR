# AMAH with fixed anchor-overlap angle th: U = cos(th) u0 e1^T + sin(th) Uperp (Frobenius-normalized)
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentLIFT")
import numpy as np, torch
from aht import *
torch.set_num_threads(1)
n=int(sys.argv[1]); r=int(sys.argv[2]); rng=np.random.default_rng(int(sys.argv[3])); starts=int(sys.argv[4]); th=float(sys.argv[5]); D=3**n
def fr(a,X):
    X=X-torch.outer(a,a.conj()@X); X=X/torch.linalg.norm(X)
    e=torch.zeros(r,dtype=CD); e[0]=1
    return np.cos(th)*torch.outer(a,e)+np.sin(th)*X
def unpack(x):
    u0=cvec(x[:2*D]); v0=cvec(x[2*D:4*D])
    U=torch.complex(x[4*D:4*D+D*r],x[4*D+D*r:4*D+2*D*r]).reshape(D,r)
    o=4*D+2*D*r
    V=torch.complex(x[o:o+D*r],x[o+D*r:o+2*D*r]).reshape(D,r)
    return u0,v0,fr(u0,U),fr(v0,V)
def parts(x):
    u0,v0,U,V=unpack(x)
    zabs=sum(sabs(sectors(Fvals(u0,V[:,k],U[:,k],v0,n),n)[1:]).sum() for k in range(r))
    e0=sectors(Fvals(u0,v0,u0,v0,n),n)[1:].sum().real
    e1=sum(sectors(Fvals(U[:,k],V[:,l],U[:,k],V[:,l],n),n)[1:].sum().real for k in range(r) for l in range(r))
    return zabs,e0,e1
def f(x):
    zabs,e0,e1=parts(x)
    rhs=t*np.sin(th)**2+torch.sqrt(torch.clamp(e0*e1,min=0)+1e-30)
    return (rhs-zabs)/rhs
best=9
for s in range(starts):
    val,x=minimize(f,rng.standard_normal(4*D+4*D*r),iters=800)
    if val<best: best=val; bx=x
    print('start',s,'rel %.3e'%val,flush=True)
print('n',n,'r',r,'th',th,'best',best,[q.item() for q in parts(bx)])
