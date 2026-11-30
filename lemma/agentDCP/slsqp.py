# SLSQP on the rank-2 slice with fixed ratio rho; constraints = all pair traces (real+imag). modes as in alsearch.
import torch,sys,time,itertools,numpy as np
from scipy.optimize import minimize
from dlib import *
from alsearch import pairtraces, objective
def make(n,rho,mode,real=False):
    D=3**n; npar=(2 if real else 4)*D*2
    def unpack(v):
        v=torch.as_tensor(v)
        if real: X=v[:D*2].reshape(D,2).to(CD); Y=v[D*2:].reshape(D,2).to(CD)
        else:
            X=torch.complex(v[:D*2].reshape(D,2),v[D*2:2*D*2].reshape(D,2)); Y=torch.complex(v[2*D*2:3*D*2].reshape(D,2),v[3*D*2:].reshape(D,2))
        x=orth(X); y=orth(Y); return x,y
    sv=torch.tensor([1.,rho],dtype=torch.float64).to(CD)
    def f(v):
        v=torch.tensor(v,requires_grad=True); x,y=unpack(v); o=objective(dcp_block(x,y,n),mode); o.backward()
        return o.item(), v.grad.numpy().copy()
    def cfun(v):
        x,y=unpack(torch.tensor(v)); r=sector_coords_high(x@torch.diag(sv)@y.conj().T,n)/rho
        return torch.cat([r.real,r.imag]).numpy() if not real else r.real.numpy()
    def cjac(v):
        vv=torch.tensor(v)
        def g(w):
            x,y=unpack(w); r=sector_coords_high(x@torch.diag(sv)@y.conj().T,n)/rho
            return torch.cat([r.real,r.imag]) if not real else r.real
        return torch.autograd.functional.jacobian(g,vv,vectorize=True).numpy()
    return npar,f,cfun,cjac,unpack
def run(n,rho,mode,v0,real=False,maxiter=3000):
    npar,f,cfun,cjac,unpack=make(n,rho,mode,real)
    res=minimize(f,v0,jac=True,method='SLSQP',constraints=[dict(type='eq',fun=cfun,jac=cjac)],options=dict(maxiter=maxiter,ftol=1e-14))
    x,y=unpack(torch.tensor(res.x)); sv=torch.tensor([1.,rho],dtype=torch.float64).to(CD)
    return res,x@torch.diag(sv)@y.conj().T
if __name__=='__main__':
    n=int(sys.argv[1]); rho=float(sys.argv[2]); ns=int(sys.argv[3]); seed=int(sys.argv[4]); mode=sys.argv[5]; real=(len(sys.argv)>6 and sys.argv[6]=='real')
    rng=np.random.default_rng(seed); D=3**n
    for k in range(ns):
        t0=time.time(); res,C=run(n,rho,mode,rng.standard_normal((2 if real else 4)*D*2),real)
        st=dcp_stats(C,n); M=st['M']; e=st['eig']; x,y,s=svdframe(C); s1=(S1(x*s.to(CD),y,n)/(s**2).sum()).item()
        print(k,mode,res.status,'rho %.4f slice/s2^2 %.1e eig/tr %.6f %.6f gamma %.5f%+.5fi |g| %.5f beta %.5f %.5f S1/S %.5f (%.0fs)'%(
            st['ratio'],st['slice']*(1+rho**2)/rho**2,e[0]/sum(e),e[1]/sum(e),M[0,1].real,M[0,1].imag,M[0,1].abs(),M[0,0].real-1,M[1,1].real-1,s1,time.time()-t0),flush=True)
        torch.save(C,'pts/sq_%s_n%d_r%g_%d_%d%s.pt'%(mode,n,rho,seed,k,'_re' if real else ''))
