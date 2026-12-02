# LIFT-1 configuration: anchors u0'(x)w, v0'(x)w (w=|0> at site c = first site), u1,v1 arbitrary on c(x)A
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentLIFT")
import numpy as np, torch
from aht import *
torch.set_num_threads(1)
nA=int(sys.argv[1]); n=nA+1; DA=3**nA; D=3**n; rng=np.random.default_rng(int(sys.argv[2])); starts=int(sys.argv[3]); mode=sys.argv[4]
w=torch.zeros(3,dtype=CD); w[0]=1
def make(x):
    u0p=cvec(x[:2*DA]); v0p=cvec(x[2*DA:4*DA])
    u0=torch.kron(w,u0p); v0=torch.kron(w,v0p)
    if mode=='free':
        u1=cvec(x[4*DA:4*DA+2*D]); v1=cvec(x[4*DA+2*D:4*DA+4*D])
    else: # GHZ-type pair from the EI counterexample
        p=torch.zeros(DA,dtype=CD); p[0]=1; pp=torch.zeros(DA,dtype=CD); pp[-1]=1
        e0=torch.zeros(3,dtype=CD); e0[0]=1; e1=torch.zeros(3,dtype=CD); e1[1]=1
        u1=(torch.kron(e0,p)+torch.kron(e1,pp))/np.sqrt(2); v1=(torch.kron(e0,pp)+torch.kron(e1,p))/np.sqrt(2)
    return u0,u1,v0,v1
def f(x):
    u0,u1,v0,v1=make(x)
    zs,e0,e1,DU2,DV2=quantities(u0,u1,v0,v1,n)
    rhs=t*torch.sqrt(DU2*DV2+1e-30)+torch.sqrt(torch.clamp(e0*e1,min=0)+1e-30)
    return (rhs-sabs(zs).sum())/rhs
best=9
for s in range(starts):
    val,x=minimize(f,rng.standard_normal(4*DA+4*D),iters=500)
    print('start',s,'rel %.3e'%val,flush=True); best=min(best,val)
print('best',best)
