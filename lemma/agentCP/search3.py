# CP search with singular-value floor: penalty lam*(S2/S0 + relu(rho - s2/s1)^2). seed 'unc' (bad unconstrained corner) or 'rand'.
import torch,sys
from cplib import *
n=int(sys.argv[1]); rho=float(sys.argv[2]); seedtype=sys.argv[3]; ns=int(sys.argv[4]); seed=int(sys.argv[5])
torch.manual_seed(seed); D=3**n
def svdvec(X,Y):
    QX,RX=torch.linalg.qr(X); QY,RY=torch.linalg.qr(Y); U,s,Vh=torch.linalg.svd(RX@RY.conj().T)
    return QX@U, QY@Vh.conj().T, s
for st in range(ns):
    p=torch.randn(4,D,2).requires_grad_(True)
    if seedtype=='unc':
        opt=torch.optim.LBFGS([p],max_iter=200,line_search_fn='strong_wolfe')
        def cl():
            opt.zero_grad(); l=torch.linalg.eigvalsh(Gfast(torch.complex(p[0],p[1]),torch.complex(p[2],p[3]),n))[0]; l.backward(); return l
        opt.step(cl)
    for lam in [0.01,0.1,1.,10.,100.,1e3,1e4,1e5,1e6]:
        opt=torch.optim.LBFGS([p],max_iter=200,line_search_fn='strong_wolfe',tolerance_grad=1e-12,tolerance_change=1e-15)
        def closure():
            opt.zero_grad(); X=torch.complex(p[0],p[1]);Y=torch.complex(p[2],p[3])
            f0=S0(X,Y,n); s2=S2(X,Y,n); x,y,s=svdvec(X,Y); G=Gfast(x,y,n,iso=False)
            loss=torch.linalg.eigvalsh(G)[0]/torch.trace(G).real+lam*(s2/f0+torch.relu(rho-s[1]/s[0])**2)
            loss.backward(); return loss
        opt.step(closure)
    with torch.no_grad():
        X=torch.complex(p[0],p[1]);Y=torch.complex(p[2],p[3]); f0=S0(X,Y,n); s2=S2(X,Y,n); s1=S1(X,Y,n)
        x,y,s=svdvec(X,Y); G=Gfast(x,y,n,iso=False); e=torch.linalg.eigvalsh(G); xi=torch.linalg.eigvalsh(Xi(x,y,n))
        print(seedtype,rho,st,'S2/S=%.1e S1/S=%.4f s2/s1=%.4f'%((s2/f0).item(),(s1/f0).item(),(s[1]/s[0]).item()),'eigG/TrG',[round(v,6) for v in (e/e.sum()).tolist()],'eigXi',[round(v,4) for v in xi.tolist()],flush=True)
        torch.save((x,y,s),f's3_{n}_{rho}_{seedtype}_{seed}_{st}.pt')
