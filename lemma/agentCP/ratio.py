# homotopy in the singular-value ratio: min lambda_min(G) on slice with s2/s1 = rho, warm start from exact family
import torch,sys
from cplib import *
from exact_cex_float import C_tau
n=3
def svdvec(X,Y):
    QX,RX=torch.linalg.qr(X); QY,RY=torch.linalg.qr(Y); U,s,Vh=torch.linalg.svd(RX@RY.conj().T)
    return QX@U, QY@Vh.conj().T, s
C=C_tau(0.05); U,s,Vh=torch.linalg.svd(C); s=s[:2]/s[0]
X=U[:,:2]*s.sqrt(); Y=Vh[:2].conj().T*s.sqrt()
p=torch.stack([X.real,X.imag,Y.real,Y.imag]).clone().requires_grad_(True)
for rho in [0.005,0.01,0.015,0.02,0.03,0.04,0.06,0.08,0.1,0.15,0.2,0.3,0.5]:
    for lam in [1e2,1e4,1e6]:
        opt=torch.optim.LBFGS([p],max_iter=500,line_search_fn='strong_wolfe',tolerance_grad=1e-13,tolerance_change=1e-16)
        def closure():
            opt.zero_grad(); X=torch.complex(p[0],p[1]);Y=torch.complex(p[2],p[3])
            f0=S0(X,Y,n); s2=S2(X,Y,n); x,y,s=svdvec(X,Y); G=Gfast(x,y,n,iso=False)
            loss=torch.linalg.eigvalsh(G)[0]+lam*(s2/f0+(s[1]/s[0]-rho)**2)
            loss.backward(); return loss
        opt.step(closure)
    with torch.no_grad():
        X=torch.complex(p[0],p[1]);Y=torch.complex(p[2],p[3]); f0=S0(X,Y,n); s2=S2(X,Y,n); x,y,s=svdvec(X,Y)
        e=torch.linalg.eigvalsh(Gfast(x,y,n,iso=False))
        print('rho',rho,'S2/S %.1e'%(s2/f0).item(),'s2/s1 %.4f'%(s[1]/s[0]).item(),'lmin %.6f'%e[0].item(),flush=True)
        torch.save((x,y,s),f'ratio_{rho}.pt')
