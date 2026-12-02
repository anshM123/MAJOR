import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentLIFT")
import numpy as np, torch, time
from aht import *
torch.set_num_threads(1)
rng=np.random.default_rng(int(sys.argv[2])); n=int(sys.argv[1]); D=3**n; starts=int(sys.argv[3])
# relative slack: slack / (t DU DV + sqrt(e0 e1)) to avoid trivial collapse
def f(x):
    vs=[cvec(x[2*D*k:2*D*(k+1)]) for k in range(4)]
    zs,e0,e1,DU2,DV2=quantities(*vs,n)
    rhs=t*torch.sqrt(DU2*DV2+1e-30)+torch.sqrt(torch.clamp(e0*e1,min=0)+1e-30)
    return (rhs-sabs(zs).sum())/rhs
res=[]
for s in range(starts):
    val,x=minimize(f,rng.standard_normal(8*D),iters=500)
    vs=[cvec(x[2*D*k:2*D*(k+1)]).numpy() for k in range(4)]
    zs,e0,e1,DU2,DV2=[q.detach().numpy() if hasattr(q,'detach') else q for q in quantities(*[torch.tensor(v) for v in vs],n)]
    def schmidt(v):
        return np.round(np.linalg.svd(v.reshape(3,-1),compute_uv=False),3)
    print('val %.2e e0 %.3f e1 %.3f DU %.3f DV %.3f |<u0u1>| %.3f |<v0v1>| %.3f |<u0v0>| %.3f |<u1v1>| %.3f'%(val,e0,e1,np.sqrt(DU2),np.sqrt(DV2),abs(np.vdot(vs[0],vs[1])),abs(np.vdot(vs[2],vs[3])),abs(np.vdot(vs[0],vs[2])),abs(np.vdot(vs[1],vs[3]))))
    print('   |z_S|',np.round(np.abs(zs),3),' schmidt u0',schmidt(vs[0]),'v0',schmidt(vs[2]),'u1',schmidt(vs[1]),'v1',schmidt(vs[3]))
