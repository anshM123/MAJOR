"""inner-solver reliability: g_i from 256 starts vs 3000 starts vs LBFGS on M = a b^dag (torch)"""
import sys; sys.path.insert(0,'.')
from gslib import *
f=sys.argv[1]; n=int(sys.argv[2])
C=torch.tensor(np.load(f)); Y,Z=rank2_factors(C/C.norm())
for i in range(n):
    Q,TY,TZ,Ys,Zs=qmat(Y,Z,n,i); rY,rZ=len(TY),len(TZ)
    r1=rank2_min(Q,rY,rZ,starts=256,iters=300,rng=np.random.default_rng(1))
    r2=rank2_min(Q,rY,rZ,starts=3000,iters=300,rng=np.random.default_rng(2))
    Qt=torch.tensor(Q); best=np.inf
    g=torch.Generator().manual_seed(3)
    for st in range(200):
        Pp=torch.randn(2*(rY+rZ)*2,generator=g,dtype=torch.float64).requires_grad_(True)
        opt=torch.optim.LBFGS([Pp],max_iter=500,tolerance_grad=1e-12,tolerance_change=1e-15,line_search_fn='strong_wolfe')
        def fval():
            a=torch.complex(Pp[:2*rY],Pp[2*rY:4*rY]).reshape(rY,2); b=torch.complex(Pp[4*rY:4*rY+2*rZ],Pp[4*rY+2*rZ:]).reshape(rZ,2)
            M=(a@b.conj().T).reshape(-1); return (M.conj()@Qt@M).real/(M.abs()**2).sum()
        def cl():
            opt.zero_grad(); v=fval(); v.backward(); return v
        opt.step(cl); best=min(best,fval().item())
    vals=np.array([r[0] for r in r2])
    print(f'site {i} dims {rY},{rZ}: g/mu 256-alt {r1[0][0]/mu(n-1):.6f} 3000-alt {r2[0][0]/mu(n-1):.6f} LBFGS200 {best/mu(n-1):.6f}  frac of 3000 starts within 1e-6 of best: {(vals<r2[0][0]+1e-6*mu(n-1)).mean():.3f}  lam_min(Q)/mu {np.linalg.eigvalsh(Q)[0]/mu(n-1):.4f}',flush=True)
