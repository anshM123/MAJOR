# CP search: minimise lambda_min(G)/TrG + lam*S2/S0 over X,Y (C = X Y^dag), homotopy in lam.
# seeds: rand | unc (from unconstrained bad corner, padded/random) | skew | thick
import torch,sys,math
from cplib import *
n=int(sys.argv[1]); seedtype=sys.argv[2]; ns=int(sys.argv[3]); seed=int(sys.argv[4])
torch.manual_seed(seed); D=3**n
def svdvec(X,Y):
    QX,RX=torch.linalg.qr(X); QY,RY=torch.linalg.qr(Y); U,s,Vh=torch.linalg.svd(RX@RY.conj().T)
    return QX@U, QY@Vh.conj().T, s
def onehot(i,n,b0,b1):
    v=torch.zeros((3,)*n,dtype=CD); idx=[b0]*n; idx[i]=b1; v[tuple(idx)]=1; return v.reshape(-1)
def seedXY():
    if seedtype=='rand':
        return torch.randn(D,2,dtype=CD),torch.randn(D,2,dtype=CD)
    if seedtype=='unc':
        # minimise unconstrained first
        p=torch.randn(4,D,2,requires_grad=True)
        opt=torch.optim.LBFGS([p],max_iter=300,line_search_fn='strong_wolfe')
        def cl():
            opt.zero_grad(); l=torch.linalg.eigvalsh(Gfast(torch.complex(p[0],p[1]),torch.complex(p[2],p[3]),n))[0]; l.backward(); return l
        opt.step(cl); p=p.detach()
        return torch.complex(p[0],p[1]),torch.complex(p[2],p[3])
    if seedtype in ('skew','thick'):
        w=torch.exp(2j*math.pi*torch.arange(n)/n); u=torch.ones(n,dtype=CD)/math.sqrt(n)
        e=[onehot(i,n,0,1) for i in range(n)]; h=[onehot(i,n,1,0) for i in range(n)]
        z=sum(u[i]*e[i] for i in range(n)); a=sum(w[i]*e[i] for i in range(n))/math.sqrt(n)
        b=sum(w[i]*h[i] for i in range(n))/math.sqrt(n); v=-sum(u[i]*h[i] for i in range(n))
        X=torch.stack([z,a],1); Y=torch.stack([b,v],1)
        if seedtype=='thick':
            g=torch.zeros((3,)*n,dtype=CD); g[(2,)*n]=1
            X=X+0.5*torch.randn(D,2,dtype=CD)*0.3; Y=Y+0.3*torch.randn(D,2,dtype=CD)
            X[:,0]+=0.5*g.reshape(-1)
        else:
            X=X+0.05*torch.randn(D,2,dtype=CD); Y=Y+0.05*torch.randn(D,2,dtype=CD)
        return X,Y
for st in range(ns):
    X0,Y0=seedXY()
    p=torch.stack([X0.real,X0.imag,Y0.real,Y0.imag]).clone().requires_grad_(True)
    for lam in [0.1,1.,10.,100.,1e3,1e4,1e5,1e6]:
        opt=torch.optim.LBFGS([p],max_iter=300,line_search_fn='strong_wolfe',tolerance_grad=1e-12,tolerance_change=1e-15)
        def closure():
            opt.zero_grad(); X=torch.complex(p[0],p[1]);Y=torch.complex(p[2],p[3])
            f0=S0(X,Y,n); s2=S2(X,Y,n)
            x,y,s=svdvec(X,Y); G=Gfast(x,y,n,iso=False)
            loss=torch.linalg.eigvalsh(G)[0]/torch.trace(G).real+lam*s2/f0 + 1e-3*(s[0]/s[1]-1)**2*0
            loss.backward(); return loss
        opt.step(closure)
    with torch.no_grad():
        X=torch.complex(p[0],p[1]);Y=torch.complex(p[2],p[3]); f0=S0(X,Y,n); s2=S2(X,Y,n); s1=S1(X,Y,n)
        x,y,s=svdvec(X,Y); G=Gfast(x,y,n,iso=False); e=torch.linalg.eigvalsh(G)
        mr=[min(torch.linalg.eigvalsh(marg(Z.reshape((3,)*n+(2,)),(i,),n).reshape(3,2,3,2).diagonal(dim1=1,dim2=3).sum(-1))[0].item() for Z in (x,y)) for i in range(n)]
        print(seedtype,st,'S2/S=%.1e S1/S=%.4f s2/s1=%.4f'%((s2/f0).item(),(s1/f0).item(),(s[1]/s[0]).item()),'eigG/TrG',[round(v,6) for v in (e/e.sum()).tolist()],'minmarg',[round(v,4) for v in mr],flush=True)
        torch.save((x,y,s),f'sr_{n}_{seedtype}_{seed}_{st}.pt')
