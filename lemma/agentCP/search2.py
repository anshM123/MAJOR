# CP search with full-qutrit-support forcing: penalty mu*sum relu(delta - lambda_min(site marginal)) for X and Y.
import torch,sys,math
from cplib import *
n=int(sys.argv[1]); delta=float(sys.argv[2]); ns=int(sys.argv[3]); seed=int(sys.argv[4])
torch.manual_seed(seed); D=3**n
def svdvec(X,Y):
    QX,RX=torch.linalg.qr(X); QY,RY=torch.linalg.qr(Y); U,s,Vh=torch.linalg.svd(RX@RY.conj().T)
    return QX@U, QY@Vh.conj().T, s
def minmarg(Z):
    T=Z.reshape((3,)*n+(2,)); return torch.stack([torch.linalg.eigvalsh(marg(T,(i,),n).reshape(3,2,3,2).diagonal(dim1=1,dim2=3).sum(-1))[0] for i in range(n)])
for st in range(ns):
    p=torch.randn(4,D,2).requires_grad_(True)
    for lam in [0.1,1.,10.,100.,1e3,1e4,1e5,1e6]:
        opt=torch.optim.LBFGS([p],max_iter=300,line_search_fn='strong_wolfe',tolerance_grad=1e-12,tolerance_change=1e-15)
        def closure():
            opt.zero_grad(); X=torch.complex(p[0],p[1]);Y=torch.complex(p[2],p[3])
            f0=S0(X,Y,n); s2=S2(X,Y,n)
            x,y,s=svdvec(X,Y); G=Gfast(x,y,n,iso=False)
            pen=torch.relu(delta-minmarg(x)).pow(2).sum()+torch.relu(delta-minmarg(y)).pow(2).sum()
            loss=torch.linalg.eigvalsh(G)[0]/torch.trace(G).real+lam*(s2/f0+pen)
            loss.backward(); return loss
        opt.step(closure)
    with torch.no_grad():
        X=torch.complex(p[0],p[1]);Y=torch.complex(p[2],p[3]); f0=S0(X,Y,n); s2=S2(X,Y,n); s1=S1(X,Y,n)
        x,y,s=svdvec(X,Y); G=Gfast(x,y,n,iso=False); e=torch.linalg.eigvalsh(G)
        print(delta,st,'S2/S=%.1e S1/S=%.4f s2/s1=%.4f'%((s2/f0).item(),(s1/f0).item(),(s[1]/s[0]).item()),'eigG/TrG',[round(v,6) for v in (e/e.sum()).tolist()],'minmarg',[round(v,4) for v in torch.cat([minmarg(x),minmarg(y)]).tolist()],flush=True)
        torch.save((x,y,s),f's2_{n}_{delta}_{seed}_{st}.pt')
