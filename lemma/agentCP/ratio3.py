# ratio homotopy with hard ratio: C = X diag(1,rho) Y^dag, X,Y constrained orthonormal; exact projection (Gauss-Newton)
import torch,sys,itertools
from cplib import *
from exact_cex_float import C_tau
n=3; D=27
pairs=list(itertools.combinations(range(n),2))
def unpack(q): return torch.complex(q[0],q[1]),torch.complex(q[2],q[3])
def resid(qf,rho):
    X,Y=unpack(qf.reshape(4,D,2)); C=X@torch.diag(torch.tensor([1.,rho],dtype=CD))@Y.conj().T; Ct=C.reshape((3,)*6)
    r=torch.cat([ptrace(Ct,J,n).reshape(-1) for J in pairs]+[(X.conj().T@X-torch.eye(2,dtype=CD)).reshape(-1),(Y.conj().T@Y-torch.eye(2,dtype=CD)).reshape(-1)])
    return torch.cat([r.real,r.imag])
def project(q,rho):
    qf=q.reshape(-1).clone()
    for it in range(60):
        r=resid(qf,rho)
        if r.norm()<1e-13: break
        Jm=torch.autograd.functional.jacobian(lambda z: resid(z,rho),qf)
        qf=qf-torch.linalg.lstsq(Jm,r.unsqueeze(1),driver='gelsd').solution.squeeze(1)
    return qf.reshape(4,D,2),resid(qf,rho).norm().item()
tau=float(sys.argv[1]) if len(sys.argv)>1 else 0.05
C=C_tau(tau); U,s,Vh=torch.linalg.svd(C); rho0=(s[1]/s[0]).item()
X=U[:,:2]; Y=Vh[:2].conj().T
q=torch.stack([X.real,X.imag,Y.real,Y.imag]).clone()
import numpy as np
for rho in np.geomspace(rho0,0.5,25):
    q,res=project(q,rho)
    for rep in range(3):
        p=q.clone().requires_grad_(True)
        opt=torch.optim.LBFGS([p],max_iter=100,line_search_fn='strong_wolfe')
        def closure():
            opt.zero_grad(); X,Y=unpack(p); x=orth(X); y=orth(Y)
            loss=torch.linalg.eigvalsh(Gfast(x,y,n,iso=False))[0]+1e3*resid(p.reshape(-1),rho).pow(2).sum()
            loss.backward(); return loss
        opt.step(closure)
        q,res=project(p.detach(),rho)
    with torch.no_grad():
        X,Y=unpack(q); C=X@torch.diag(torch.tensor([1.,rho],dtype=CD))@Y.conj().T
        U,s,Vh=torch.linalg.svd(C); e=torch.linalg.eigvalsh(Gfast(U[:,:2],Vh[:2].conj().T,n,iso=False))
        print('rho %.4f'%rho,'resid %.1e'%res,'actual s2/s1 %.4f'%(s[1]/s[0]).item(),'lmin %.6f'%e[0].item(),flush=True)
        torch.save(C,f'ratio3_{rho:.4f}.pt')
