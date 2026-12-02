import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentLIFT")
import numpy as np, torch
from aht import *
from killers import anchors
torch.set_num_threads(1)
name=sys.argv[1]; r=int(sys.argv[2]); rng=np.random.default_rng(int(sys.argv[3])); starts=int(sys.argv[4]); th=float(sys.argv[5]); mode=sys.argv[6]
n,u0,v0=anchors(name); D=3**n
I=torch.eye(D,dtype=CD)
def fr(a,X):
    X=X-torch.outer(a,a.conj()@X); X=X/torch.linalg.norm(X)
    e=torch.zeros(r,dtype=CD); e[0]=1
    return np.cos(th)*torch.outer(a,e)+np.sin(th)*X
cols=[]
for a in range(D):
    cols.append(torch.stack([sectors(Fvals(u0,I[:,b],I[:,a],v0,n),n)[1:] for b in range(D)]))
Z=torch.stack(cols,dim=1).permute(2,0,1)
e0=sectors(Fvals(u0,v0,u0,v0,n),n)[1:].sum().real
def parts(x):
    U=fr(u0,torch.complex(x[:D*r],x[D*r:2*D*r]).reshape(D,r)); V=fr(v0,torch.complex(x[2*D*r:3*D*r],x[3*D*r:]).reshape(D,r))
    if mode=='fd': lhs=sum(torch.linalg.svdvals(V.conj().T@Z[s]@U).sum() for s in range(Z.shape[0]))
    elif mode=='amah': lhs=sum(sabs(torch.einsum('bk,sba,ak->sk',V.conj(),Z,U)).sum() for _ in [0])
    else: lhs=sabs(torch.einsum('bk,sba,ak->s',V.conj(),Z,U)).sum()   # mah
    e1=sum(sectors(Fvals(U[:,k],V[:,l],U[:,k],V[:,l],n),n)[1:].sum().real for k in range(r) for l in range(r))
    return lhs,e1
def f(x):
    lhs,e1=parts(x)
    rhs=t*np.sin(th)**2+torch.sqrt(torch.clamp(e0*e1,min=0)+1e-30)
    return (rhs-lhs)/rhs
best=9
for s in range(starts):
    val,x=minimize(f,rng.standard_normal(4*D*r),iters=600)
    if val<best: best=val; bx=x
print(name,mode,'r',r,'th',th,'e0 %.4f'%e0.item(),'best rel %.3e'%best,[q.item() for q in parts(bx)],flush=True)
