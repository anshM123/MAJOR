# TT test: maximise TrXi = Tr G - 4 = sum_kl ||B(x_k,y_l)||^2 on rank-2 slice (penalty homotopy)
import torch,sys
from cplib import *
n=int(sys.argv[1]); ns=int(sys.argv[2]); seed=int(sys.argv[3]); torch.manual_seed(seed); D=3**n
def svdvec(X,Y):
    QX,RX=torch.linalg.qr(X); QY,RY=torch.linalg.qr(Y); U,s,Vh=torch.linalg.svd(RX@RY.conj().T)
    return QX@U, QY@Vh.conj().T, s
for st in range(ns):
    p=torch.randn(4,D,2).requires_grad_(True)
    for lam in [0.1,1.,10.,100.,1e3,1e4,1e5,1e6]:
        opt=torch.optim.LBFGS([p],max_iter=300,line_search_fn='strong_wolfe',tolerance_grad=1e-12,tolerance_change=1e-15)
        def closure():
            opt.zero_grad(); X=torch.complex(p[0],p[1]);Y=torch.complex(p[2],p[3])
            f0=S0(X,Y,n); s2=S2(X,Y,n); x,y,s=svdvec(X,Y); K=Kten(x,y,n)
            loss=-(K.abs()**2).sum()+lam*s2/f0
            loss.backward(); return loss
        opt.step(closure)
    with torch.no_grad():
        X=torch.complex(p[0],p[1]);Y=torch.complex(p[2],p[3]); f0=S0(X,Y,n); s2=S2(X,Y,n); s1=S1(X,Y,n)
        x,y,s=svdvec(X,Y); G=Gfast(x,y,n,iso=False); e=torch.linalg.eigvalsh(G)
        print(st,'S2/S=%.1e S1/S=%.4f s2/s1=%.4f TrXi=%.6f'%((s2/f0).item(),(s1/f0).item(),(s[1]/s[0]).item(),(torch.trace(G).real-4).item()),'eigG',[round(v,5) for v in e.tolist()],flush=True)
        torch.save((x,y,s),f'tt_{n}_{seed}_{st}.pt')
