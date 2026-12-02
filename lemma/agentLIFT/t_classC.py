# Adversarial AH on Theorem C class: u0 = X (x) p, v0 = |22> beta (x) p, X in span{0,1}^2 (x) C^3, spectators p=|0..0> on extra sites
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentLIFT")
import numpy as np, torch
from aht import *
torch.set_num_threads(1)
nsp=int(sys.argv[1]); n=3+nsp; D=3**n; rng=np.random.default_rng(int(sys.argv[2])); starts=int(sys.argv[3]); th=float(sys.argv[4])
mask=torch.zeros(27,dtype=CD)
for i in range(2):
    for j in range(2):
        for k in range(3): mask[9*i+3*j+k]=1
p=ket([0]*nsp) if nsp>0 else torch.ones(1,dtype=CD)
def frame(a,b):
    b=b-torch.vdot(a,b)*a; b=b/torch.linalg.vector_norm(b); return np.cos(th)*a+np.sin(th)*b
def parts(x):
    X=cvec(x[:54]); X=X*mask; X=X/torch.linalg.vector_norm(X)
    be=cvec(x[54:60]); v0c=torch.kron(ket([2,2]),be)
    u0=torch.kron(X,p); v0=torch.kron(v0c,p)
    u1=frame(u0,cvec(x[60:60+2*D])); v1=frame(v0,cvec(x[60+2*D:60+4*D]))
    zs,e0,e1,DU2,DV2=quantities(u0,u1,v0,v1,n)
    rhs=t*torch.sqrt(DU2*DV2+1e-30)+torch.sqrt(torch.clamp(e0*e1,min=0)+1e-30)
    return sabs(zs).sum(),rhs
def f(x):
    l,r=parts(x); return (r-l)/r
best=9
for s in range(starts):
    v,x=minimize(f,rng.standard_normal(60+4*D),iters=500)
    best=min(best,v)
print('class C, n=%d (nsp=%d), th=%.2f: min rel AH slack %.3e'%(n,nsp,th,best),flush=True)
