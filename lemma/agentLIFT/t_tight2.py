import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentLIFT")
import numpy as np, torch, time
from aht import *
torch.set_num_threads(1)
rng=np.random.default_rng(int(sys.argv[2])); n=int(sys.argv[1]); D=3**n; starts=int(sys.argv[3]); th=float(sys.argv[4])
def frame(a,b):
    b=b-torch.vdot(a,b)*a; b=b/torch.linalg.vector_norm(b)
    return a, np.cos(th)*a+np.sin(th)*b
def vecs(x):
    w=[cvec(x[2*D*k:2*D*(k+1)]) for k in range(4)]
    u0,u1=frame(w[0],w[1]); v0,v1=frame(w[2],w[3]); return u0,u1,v0,v1
def f(x):
    zs,e0,e1,DU2,DV2=quantities(*vecs(x),n)
    rhs=t*torch.sqrt(DU2*DV2+1e-30)+torch.sqrt(torch.clamp(e0*e1,min=0)+1e-30)
    return (rhs-sabs(zs).sum())/rhs
def schmidt(v):
    return np.round(np.linalg.svd(v.reshape(3,-1),compute_uv=False),3)
for s in range(starts):
    val,x=minimize(f,rng.standard_normal(8*D),iters=800)
    vs=[v.detach() for v in vecs(x)]
    zs,e0,e1,DU2,DV2=quantities(*vs,n); vs=[v.numpy() for v in vs]
    print('val %.2e e0 %.3f e1 %.3f |<u0v0>| %.3f |<u1v1>| %.3f |<u0v1>| %.3f |<u1v0>| %.3f'%(val,e0,e1,abs(np.vdot(vs[0],vs[2])),abs(np.vdot(vs[1],vs[3])),abs(np.vdot(vs[0],vs[3])),abs(np.vdot(vs[1],vs[2]))))
    print('   |z_S|',np.round(np.abs(zs.numpy()),3),' sch u0',schmidt(vs[0]),'v0',schmidt(vs[2]),'u1',schmidt(vs[1]),'v1',schmidt(vs[3]))
