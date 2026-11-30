# Solve linear constraints for (mu,nu) given limit-corner xi1,eta1; report nullspace and achievable <nu,mu>
import torch
from cplib import *
p=torch.load('limit_best.pt'); v=torch.complex(p[0],p[1]); xi1,xi2,eta1,eta2=v
eta1=eta1-torch.vdot(xi1,eta1)/torch.vdot(xi1,xi1)*xi1
nrm=lambda a:a/a.norm()
xi1,xi2,eta1,eta2=map(nrm,(xi1,xi2,eta1,eta2))
print('<eta1,xi1>',torch.vdot(eta1,xi1).abs().item(),'<eta2,xi2>',torch.vdot(eta2,xi2).item())
def cons(w):
    mu=torch.complex(w[:9],w[9:18]); nu=torch.complex(w[18:27],w[27:])
    M=(torch.outer(xi1,nu.conj())+torch.outer(mu,eta1.conj())).reshape(3,3,3,3)
    T1=torch.einsum('ijik->jk',M); T2=torch.einsum('ijkj->ik',M)
    c=torch.cat([torch.vdot(nu,xi1).reshape(1),torch.vdot(eta1,mu).reshape(1),T1.reshape(-1),T2.reshape(-1)])
    return torch.cat([c.real,c.imag])
J=torch.autograd.functional.jacobian(cons,torch.zeros(36))
U,S,Vh=torch.linalg.svd(J); print('sing vals of constraint map (36 unknowns):',[round(a,6) for a in S.tolist()])
null=Vh[(S>1e-9).sum():]; print('null dim',null.shape[0])
# maximise |<nu,mu>| over unit vectors in nullspace: quadratic form
k=null.shape[0]
if k>0:
    def ip(w):
        mu=torch.complex(w[:9],w[9:18]); nu=torch.complex(w[18:27],w[27:]); return torch.vdot(nu,mu)
    best=0
    for t in range(200):
        c=torch.randn(k); w=c@null; w=w/w.norm(); best=max(best,abs(ip(w).item()))
    print('max |<nu,mu>| sampled',best)
