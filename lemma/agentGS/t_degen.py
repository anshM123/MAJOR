"""evaluate GSCI at a point with several subspace tolerances; show site-vector singular values"""
import sys; sys.path.insert(0,'.')
from gslib import *
f=sys.argv[1]; n=int(sys.argv[2])
C=torch.tensor(np.load(f)); Y,Z=rank2_factors(C/C.norm())
Rn=R(C/C.norm(),n).item()
for i in range(n):
    Ys=sv6(Y,n,i).numpy(); Zs=sv6(Z,n,i).numpy()
    print('site',i,'svY',np.array2string(np.linalg.svd(Ys,compute_uv=False)/np.linalg.svd(Ys,compute_uv=False)[0],precision=2),'svZ',np.array2string(np.linalg.svd(Zs,compute_uv=False)/np.linalg.svd(Zs,compute_uv=False)[0],precision=2))
for tol in [1e-12,1e-9,1e-6,1e-4,1e-3]:
    gs=[]
    for i in range(n):
        Q,TY,TZ,Ys,Zs=qmat(Y,Z,n,i,tol=tol); gs.append(rank2_min(Q,len(TY),len(TZ),starts=256,iters=300,rng=np.random.default_rng(1))[0][0])
    print('tol',tol,'ratio',Rn/((1-s0)*min(gs)),'g/mu',np.round(np.array(gs)/mu(n-1),4))
