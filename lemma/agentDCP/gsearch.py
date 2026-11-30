# maximise |gamma| (mode abs), -Re gamma (mode neg) or +Re gamma (mode pos) on the rank-2 slice, gamma = D(D1,D2) in SVD frame
import torch,sys,time
from dlib import *
n=int(sys.argv[1]); rho=float(sys.argv[2]); ns=int(sys.argv[3]); seed=int(sys.argv[4]); mode=sys.argv[5]
torch.manual_seed(seed); D=3**n
pr=torch.zeros(1,requires_grad=True)
def build(p):
    x=orth(torch.complex(p[0],p[1])); y=orth(torch.complex(p[2],p[3]))
    r=torch.tensor(rho) if rho>0 else torch.sigmoid(pr[0])
    return x,y,r
def val(M):
    g=M[0,1]
    return {'abs':-g.abs(),'neg':g.real,'pos':-g.real}[mode]
for k in range(ns):
    p=torch.randn(4,D,2).requires_grad_(True); params=[p]+([pr] if rho<=0 else [])
    t0=time.time()
    for lam in [1.,10.,1e2,1e3,1e4,1e5,1e6,1e7,1e8]:
        opt=torch.optim.LBFGS(params,max_iter=1500,line_search_fn='strong_wolfe',tolerance_grad=1e-13,tolerance_change=1e-16)
        def closure():
            opt.zero_grad(); x,y,r=build(p); sv=torch.stack([torch.ones((),dtype=torch.float64),r]).to(CD)
            loss=val(dcp_block(x,y,n))+lam*S2(x*sv,y,n)/r**2; loss.backward(); return loss
        opt.step(closure)
    with torch.no_grad():
        x,y,r=build(p); sv=torch.stack([torch.ones((),dtype=torch.float64),r]).to(CD); C=x@torch.diag(sv)@y.conj().T
        st=dcp_stats(C,n); M=st['M']; s1=(S1(x*sv,y,n)/(1+r**2)).item()
    print(k,mode,'rho %.4f slice/s2^2 %.1e gamma %.6f%+.6fi |g| %.6f beta %.5f %.5f S1/S %.5f eigdetn %.2e (%.0fs)'%(st['ratio'],st['slice']*(1+st['ratio']**2)/st['ratio']**2,M[0,1].real,M[0,1].imag,M[0,1].abs(),M[0,0].real-1,M[1,1].real-1,s1,st['detn'],time.time()-t0),flush=True)
    torch.save(C,'pts/g%s_n%d_r%g_%d_%d.pt'%(mode,n,rho,seed,k))
