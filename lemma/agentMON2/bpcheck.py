"""Robust block-positivity check: min over pure phi, chi of B_g(phi,chi) = sum_X g(m,e) Tr(phi_X chi_X), L-BFGS + seesaw polish."""
import sys; sys.path.insert(0,'.')
import numpy as np, torch, itertools
from scipy.optimize import minimize
from olib import Op
torch.set_default_dtype(torch.float64)
def make(n,d):
    dims=[d]*n+[2]; N=n+1
    subs=[tuple(j for j in range(N) if X>>j&1) for X in range(2**N)]
    mk=[(sum(1 for j in X if j<n), int(n in X)) for X in subs]
    def rd(T,X):
        rest=[j for j in range(N) if j not in X]
        M=T.permute(*(list(X)+rest)).reshape(int(np.prod([dims[j] for j in X])) if X else 1,-1)
        return M@M.conj().T
    def B(phi,chi,g):
        P=phi.reshape(dims); Q=chi.reshape(dims); tot=0
        for X,(m,e) in zip(subs,mk):
            c=g[m][e]
            if c==0: continue
            tot=tot+c*(rd(P,X)*rd(Q,X).T).sum().real
        return tot
    return dims,B
def check(n,d,g,starts=40,seed=0):
    dims,B=make(n,d); D=int(np.prod(dims)); rng=np.random.default_rng(seed); best=(1e9,None)
    O=Op(n,d); gg=np.array(g,float)
    for s in range(starts):
        x0=rng.standard_normal(4*D)
        if s%3==0:  # start near a product phi=chi
            v=np.ones(1)
            for dd in dims:
                z=rng.standard_normal(dd)+1j*rng.standard_normal(dd); v=np.kron(v,z/np.linalg.norm(z))
            w=v+0.3*(rng.standard_normal(D)+1j*rng.standard_normal(D))/np.sqrt(D)
            x0=np.r_[v.real,v.imag,w.real,w.imag]
        def f(x):
            xt=torch.tensor(x,requires_grad=True)
            a=torch.complex(xt[:D],xt[D:2*D]); b=torch.complex(xt[2*D:3*D],xt[3*D:])
            a=a/torch.linalg.norm(a); b=b/torch.linalg.norm(b)
            v=B(a,b,g); v.backward(); return v.item(),xt.grad.numpy()
        r=minimize(f,x0,jac=True,method='L-BFGS-B',options={'maxiter':3000})
        a=r.x[:D]+1j*r.x[D:2*D]; a/=np.linalg.norm(a)
        v,phi,chi=O.seesaw(gg,rng,start=a)
        val=min(r.fun,v)
        if val<best[0]: best=(val,phi)
    return best[0]
if __name__=='__main__':
    cands={
     'n3_conjM':(3,[[0,3],[1,-2],[0,0],[0,0]]),
     'n3_cut0':(3,[[0,1.5],[2,0],[-2,-1],[1.5,0]]),
     'n4_cut0':(4,[[0,3],[0,0],[2,-1],[-3,0],[3,0]]),
    }
    which=sys.argv[1:] if len(sys.argv)>1 else list(cands)
    for name in which:
        n,g=cands[name]
        for d in ([2,3] if n==3 else [2]):
            print(name,'d=',d,'min B =',check(n,d,g),flush=True)
