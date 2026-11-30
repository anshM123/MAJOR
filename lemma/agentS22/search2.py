# like search.py but saves every converged result, and reports local-union ranks and product content
import sys, torch, numpy as np, itertools
from s22lib import *
from prodtest import prodmax
n=int(sys.argv[1]); d=int(sys.argv[2]); nstart=int(sys.argv[3]); seed=int(sys.argv[4]); tag=sys.argv[5] if len(sys.argv)>5 else ''
torch.manual_seed(seed); D=d**n; res=[]
def localranks(E,F):
    out=[]
    for i in range(n):
        M=np.hstack([E,F]).reshape((d,)*n+(4,)); M=np.moveaxis(M,i,0).reshape(d,-1)
        w=np.linalg.eigvalsh(M@M.conj().T); out.append(int((w>1e-6*w[-1]).sum()))
    return out
for s in range(nstart):
    p=torch.randn(4,D,2); p.requires_grad_(True)
    for lam in [3.,30.,300.,3000.,3e4,3e5]:
        opt=torch.optim.LBFGS([p],max_iter=400,line_search_fn='strong_wolfe',tolerance_grad=1e-12,tolerance_change=1e-15)
        def closure():
            opt.zero_grad(); X=torch.complex(p[0],p[1]); Y=torch.complex(p[2],p[3])
            f0,s1,s2,_=stats(X,Y,n,d); loss=-(s1-lam*s2)/f0; loss.backward(); return loss
        opt.step(closure)
    with torch.no_grad():
        X=torch.complex(p[0],p[1]); Y=torch.complex(p[2],p[3]); f0,s1,s2,f1=stats(X,Y,n,d)
        C=(X@Y.conj().T).numpy(); U,sv,Vh=np.linalg.svd(C); E=U[:,:2]; F=Vh[:2].conj().T
        lr=localranks(E,F); pa=prodmax(E,n,d,restarts=30)[0]; pb=prodmax(F,n,d,restarts=30)[0]
        mm=np.linalg.svd(np.hstack([E,F]),compute_uv=False)
        print(f"start {s}: ratio {(s1/f0).item():.8f} pen {(s2/f0).item():.1e} sv2/sv1 {sv[1]/sv[0]:.4f} localunion {lr} prod(ranC) {pa:.6f} prod(ranC*) {pb:.6f} minsv[EF] {mm[-1]:.3f}",flush=True)
        res.append(p.detach().clone())
torch.save(res,f"all_{n}_{d}_{seed}{tag}.pt")
