# DCP search: minimise lambda_min(M)/tr(M), M = 2x2 DCP block, on rank-2 slice, ratio s2/s1 fixed (rho>0) or free (rho<=0)
import torch,sys,time
from dlib import *
n=int(sys.argv[1]); rho=float(sys.argv[2]); ns=int(sys.argv[3]); seed=int(sys.argv[4]); tag=sys.argv[5] if len(sys.argv)>5 else 'rand'
torch.manual_seed(seed); D=3**n
def build(p):
    X=torch.complex(p[0],p[1]);Y=torch.complex(p[2],p[3])
    x=orth(X); y=orth(Y)
    if rho>0: r=torch.tensor(rho)
    else: r=torch.sigmoid(p[4][0,0]*0+pr[0])
    return x,y,r
pr=torch.zeros(1,requires_grad=True)
def run(p0):
    p=p0.clone().requires_grad_(True); params=[p]+([pr] if rho<=0 else [])
    for lam in [1.,10.,1e2,1e3,1e4,1e5,1e6,1e7,1e8]:
        opt=torch.optim.LBFGS(params,max_iter=1500,line_search_fn='strong_wolfe',tolerance_grad=1e-13,tolerance_change=1e-16)
        def closure():
            opt.zero_grad(); x,y,r=build(p)
            sv=torch.stack([torch.ones((),dtype=torch.float64),r]).to(CD)
            s2=S2(x*sv,y,n); M=dcp_block(x,y,n)
            loss=torch.linalg.eigvalsh(M)[0]/torch.trace(M).real+lam*s2/r**2
            loss.backward(); return loss
        opt.step(closure)
    with torch.no_grad():
        x,y,r=build(p); C=x@torch.diag(torch.stack([torch.ones((),dtype=torch.float64),r]).to(CD))@y.conj().T
        st=dcp_stats(C,n); S1v=S1(x*torch.stack([torch.ones((),dtype=torch.float64),r]).to(CD),y,n)/(1+r**2)
    return p,st,S1v.item(),C
for k in range(ns):
    p0=torch.randn(5,D,2)
    t0=time.time(); p,st,s1,C=run(p0)
    e=st['eig']; tr=sum(e)
    print(k,'rho %.4f slice/s2^2 %.1e S1/S %.5f eig/tr %.6f %.6f detn %.2e  (%.0fs)'%(st['ratio'],st['slice']/st['ratio']**2*(1+st['ratio']**2),s1,e[0]/tr,e[1]/tr,st['detn'],time.time()-t0),flush=True)
    torch.save(C,'pts/%s_n%d_r%g_%d_%d.pt'%(tag,n,rho,seed,k))
