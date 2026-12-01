import sys; sys.path.insert(0,'.')
from gslib import *
import gs_seeds
torch.autograd.set_detect_anomaly(False)
S=gs_seeds.seeds(4,np.random.default_rng(1004))
name,Y,Z=S[21]; print(name)
for i in range(4):
    Q,TY,TZ,Ys,Zs=qmat(Y,Z,4,i); print(i,TY.shape,TZ.shape, np.linalg.svd(Ys,compute_uv=False))
    res=rank2_min(Q,len(TY),len(TZ),starts=16,iters=60)
    print(res[0][0]/mu(3), [r[0] for r in res[:3]])
    A,B=to_AB(res[0][1],res[0][2],TY,TZ)
    Yc=Y.clone().requires_grad_(True)
    X=piece(Yc,Z,4,i,torch.tensor(A),torch.tensor(B)); v=R(X,3); v.backward(); print(v.item(), torch.isfinite(Yc.grad).all().item(), nrm2(X).item())
