# Fully decohered mixed AH: sum_S || S^{1/2} Z_S R^{1/2} ||_1 <= t sqrt(Tr R P_u0perp) sqrt(Tr S P_v0perp) + sqrt(e0 Tr Etilde(R x S))
# Z_S operator: <v1|Z_S|u1> = z_S(u0,u1,v0,v1). Build Z_S matrix columns via basis vectors.
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentLIFT")
import numpy as np, torch
from aht import *
torch.set_num_threads(1)
n=int(sys.argv[1]); r=int(sys.argv[2]); rng=np.random.default_rng(int(sys.argv[3])); starts=int(sys.argv[4]); D=3**n
th=float(sys.argv[5])
def fr(a,X):
    X=X-torch.outer(a,a.conj()@X); X=X/torch.linalg.norm(X)
    e=torch.zeros(r,dtype=CD); e[0]=1
    return np.cos(th)*torch.outer(a,e)+np.sin(th)*X
I=torch.eye(D,dtype=CD)
def Zmats(u0,v0):
    # Z[S][b,a] = z_S(u0, e_a, v0, e_b)
    cols=[]
    for a in range(D):
        rows=[sectors(Fvals(u0,I[:,b],I[:,a],v0,n),n)[1:] for b in range(D)]
        cols.append(torch.stack(rows))  # (D_b, nS)
    Z=torch.stack(cols,dim=1) # (D_b, D_a, nS)
    return Z.permute(2,0,1)
def psdsqrt(M):
    w,Vv=torch.linalg.eigh(M); w=torch.clamp(w,min=0)
    return (Vv*torch.sqrt(w).to(CD))@Vv.conj().T
def parts(x):
    u0=cvec(x[:2*D]); v0=cvec(x[2*D:4*D])
    U=fr(u0,torch.complex(x[4*D:4*D+D*r],x[4*D+D*r:4*D+2*D*r]).reshape(D,r))
    o=4*D+2*D*r
    V=fr(v0,torch.complex(x[o:o+D*r],x[o+D*r:o+2*D*r]).reshape(D,r))
    R=U@U.conj().T; S=V@V.conj().T
    Z=Zmats(u0,v0)
    # || S^{1/2} Z R^{1/2} ||_1 = || V^* Z U ||_1 (same nonzero sing values up to isometry)  
    fd=sum(torch.linalg.svdvals(V.conj().T@Z[s]@U).sum() for s in range(Z.shape[0]))
    e0=sectors(Fvals(u0,v0,u0,v0,n),n)[1:].sum().real
    e1=sum(sectors(Fvals(U[:,k],V[:,l],U[:,k],V[:,l],n),n)[1:].sum().real for k in range(r) for l in range(r))
    a=1-torch.vdot(u0,R@u0).real; b=1-torch.vdot(v0,S@v0).real
    return fd,e0,e1,a,b
def f(x):
    fd,e0,e1,a,b=parts(x)
    rhs=t*torch.sqrt(torch.clamp(a*b,min=0)+1e-30)+torch.sqrt(torch.clamp(e0*e1,min=0)+1e-30)
    return (rhs-fd)/rhs
best=9
for s in range(starts):
    val,x=minimize(f,rng.standard_normal(4*D+4*D*r),iters=500)
    if val<best: best=val; bx=x
    print('start',s,'rel %.3e'%val,flush=True)
print('best',best,[q.item() for q in parts(bx)])
