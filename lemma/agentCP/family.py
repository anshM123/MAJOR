# Exact-mechanism family: C_tau = tau^-2 (e0 xi1 + tau e1 mu)(e1 eta1 + tau e0 nu)^dag + s2 (e1 xi2)(e0 eta2)^dag
# slice holds identically in tau provided: <eta1,xi1>=<nu,xi1>=<eta1,mu>=0, Tr_1, Tr_2 of (xi1 nu^dag + mu eta1^dag) = 0,
# <nu,mu> + s2 <eta2,xi2> = 0.
import torch,itertools
from cplib import *
from verify import verify
p=torch.load('limit_best.pt'); v=torch.complex(p[0],p[1]); xi1,xi2,eta1,eta2=v
eta1=eta1-torch.vdot(xi1,eta1)/torch.vdot(xi1,xi1)*xi1
nrm=lambda a:a/a.norm(); xi1,xi2,eta1,eta2=map(nrm,(xi1,xi2,eta1,eta2))
def cons(w):
    mu=torch.complex(w[:9],w[9:18]); nu=torch.complex(w[18:27],w[27:])
    M=(torch.outer(xi1,nu.conj())+torch.outer(mu,eta1.conj())).reshape(3,3,3,3)
    c=torch.cat([torch.vdot(nu,xi1).reshape(1),torch.vdot(eta1,mu).reshape(1),torch.einsum('ijik->jk',M).reshape(-1),torch.einsum('ijkj->ik',M).reshape(-1)])
    return torch.cat([c.real,c.imag])
J=torch.autograd.functional.jacobian(cons,torch.zeros(36)); U,S,Vh=torch.linalg.svd(J); null=Vh[(S>1e-9).sum():]
def ip(w): return torch.vdot(torch.complex(w[18:27],w[27:]),torch.complex(w[:9],w[9:18]))
# maximise |<nu,mu>| over unit null vectors (small optimisation)
c=torch.randn(null.shape[0],requires_grad=True); opt=torch.optim.LBFGS([c],max_iter=200,line_search_fn='strong_wolfe')
def cl():
    opt.zero_grad(); w=c@null; l=-ip(w/w.norm()).abs(); l.backward(); return l
opt.step(cl); w=(c@null).detach(); w=w/w.norm()
mu=torch.complex(w[:9],w[9:18]); nu=torch.complex(w[18:27],w[27:]); g=torch.vdot(nu,mu)
print('|<nu,mu>| =',g.abs().item())
h=torch.vdot(eta2,xi2); eta2=eta2*(-(g/h)/(g/h).abs()).conj()   # make s2 = -<nu,mu>/<eta2,xi2> real positive
s2=(-g/torch.vdot(eta2,xi2)); print('s2',s2)
s2=s2.real
e0=torch.tensor([1,0,0],dtype=CD); e1=torch.tensor([0,1,0],dtype=CD)
kr=torch.kron
torch.save(dict(xi1=xi1,xi2=xi2,eta1=eta1,eta2=eta2,mu=mu,nu=nu,s2=s2),'family_data.pt')
for tau in [0.01,0.1,0.3,0.5,1.,2.,3.,5.,10.]:
    x1=kr(e0,xi1)+tau*kr(e1,mu); y1=kr(e1,eta1)+tau*kr(e0,nu)
    C=torch.outer(x1,y1.conj())/tau**2+s2*torch.outer(kr(e1,xi2),kr(e0,eta2).conj())
    r=verify(C,3); print('tau',tau,'s2/s1 %.4f'%(r['sv'][1]/r['sv'][0]),'slice %.1e'%r['max_rel_slice'],'lminG %.5f'%r['eigG'][0],'SC %.4f'%r['SC_value'],flush=True)
