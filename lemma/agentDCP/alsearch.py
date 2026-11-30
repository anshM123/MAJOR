# Augmented-Lagrangian search on the rank-2 slice with fixed ratio rho = s2/s1.
# modes: dcp (min lambda_min(M)/tr M), absg (max |gamma|), negg (min Re gamma), posg (max Re gamma)
import torch,sys,time,itertools
from dlib import *
def pairtraces(C,n):
    Ct=C.reshape((3,)*(2*n)); return torch.cat([ptrace(Ct,J,n).reshape(-1) for J in itertools.combinations(range(n),2)])
def objective(M,mode):
    if mode=='dcp': return torch.linalg.eigvalsh(M)[0]/torch.trace(M).real
    g=M[0,1]
    return {'absg':-g.abs(),'negg':g.real,'posg':-g.real}[mode]
def build(p,rho):
    x=orth(torch.complex(p[0],p[1])); y=orth(torch.complex(p[2],p[3]))
    sv=torch.tensor([1.,rho],dtype=torch.float64).to(CD); return x,y,sv
def al_run(p0,n,rho,mode,outer=25,verbose=False):
    p=p0.clone().requires_grad_(True)
    with torch.no_grad():
        x,y,sv=build(p,rho); m=torch.zeros_like(pairtraces(x@torch.diag(sv)@y.conj().T,n))
    lam=10./rho**2
    for it in range(outer):
        opt=torch.optim.LBFGS([p],max_iter=500,line_search_fn='strong_wolfe',tolerance_grad=1e-12,tolerance_change=1e-15)
        def closure():
            opt.zero_grad(); x,y,sv=build(p,rho); C=x@torch.diag(sv)@y.conj().T; r=pairtraces(C,n)
            loss=objective(dcp_block(x,y,n),mode)+torch.real(torch.vdot(m,r))+lam/2*(r.abs()**2).sum()
            loss.backward(); return loss
        opt.step(closure)
        with torch.no_grad():
            x,y,sv=build(p,rho); C=x@torch.diag(sv)@y.conj().T; r=pairtraces(C,n); res=(r.abs()**2).sum().item()/rho**2
            m=m+lam*r
            if res>1e-10: lam=min(lam*3,1e12)
            if verbose: print(it,res,objective(dcp_block(x,y,n),mode).item(),flush=True)
            if res<1e-24 and it>5: break
    with torch.no_grad():
        x,y,sv=build(p,rho); C=x@torch.diag(sv)@y.conj().T
    return p.detach(),C
if __name__=='__main__':
    n=int(sys.argv[1]); rho=float(sys.argv[2]); ns=int(sys.argv[3]); seed=int(sys.argv[4]); mode=sys.argv[5]; tag=sys.argv[6] if len(sys.argv)>6 else 'al'
    torch.manual_seed(seed); D=3**n
    for k in range(ns):
        t0=time.time(); p,C=al_run(torch.randn(4,D,2),n,rho,mode)
        st=dcp_stats(C,n); M=st['M']; e=st['eig']; x,y,s=svdframe(C); s1=(S1(x*s.to(CD),y,n)/(s**2).sum()).item()
        print(k,mode,'rho %.4f slice/s2^2 %.1e eig/tr %.6f %.6f gamma %.5f%+.5fi |g| %.5f beta %.5f %.5f S1/S %.5f (%.0fs)'%(
            st['ratio'],st['slice']*(1+rho**2)/rho**2,e[0]/sum(e),e[1]/sum(e),M[0,1].real,M[0,1].imag,M[0,1].abs(),M[0,0].real-1,M[1,1].real-1,s1,time.time()-t0),flush=True)
        torch.save(C,'pts/%s_%s_n%d_r%g_%d_%d.pt'%(tag,mode,n,rho,seed,k))
