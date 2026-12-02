# AH with per-site weights tvec; D-coefficient tD (default 2/3)
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentLIFT")
import numpy as np, torch, itertools
from aht import *
torch.set_num_threads(1)
n=int(sys.argv[1]); tvec=[eval(a) for a in sys.argv[2].split(",")]; rng=np.random.default_rng(int(sys.argv[3])); starts=int(sys.argv[4]); th=float(sys.argv[5]); tD=eval(sys.argv[6]) if len(sys.argv)>6 else 2/3
D=3**n
Ks,perms,Mb,sizes=setup(n)
W=torch.tensor([np.prod([tvec[j] for j in range(n) if S[j]]) for S in Ks],dtype=CD)
def sec(F): return W*(Mb@F)
def frame(a,b):
    b=b-torch.vdot(a,b)*a; b=b/torch.linalg.vector_norm(b)
    return a, np.cos(th)*a+np.sin(th)*b
def vecs(x):
    w=[cvec(x[2*D*k:2*D*(k+1)]) for k in range(4)]
    u0,u1=frame(w[0],w[1]); v0,v1=frame(w[2],w[3]); return u0,u1,v0,v1
def f(x):
    u0,u1,v0,v1=vecs(x)
    z=sec(Fvals(u0,v1,u1,v0,n))[1:]; e0=sec(Fvals(u0,v0,u0,v0,n))[1:].sum().real; e1=sec(Fvals(u1,v1,u1,v1,n))[1:].sum().real
    rhs=tD*np.sin(th)**2+torch.sqrt(torch.clamp(e0*e1,min=0)+1e-30)
    return (rhs-sabs(z).sum())/rhs
best=9
for s in range(starts):
    val,x=minimize(f,rng.standard_normal(8*D),iters=600); best=min(best,val)
    print('start',s,'%.3e'%val,flush=True)
print('tvec',tvec,'best rel slack',best)
