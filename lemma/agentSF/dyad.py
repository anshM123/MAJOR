# test user's per-dyad condition 2t <= S_B  <=>  rho := sum_k s_k^2 S1(x_k y_k^dag) / ||C||^2 <= 1
# mode 'max': maximise rho on rank-2 slice (penalty on S2); mode 'sc': maximise S1 and report rho
import sys, torch, numpy as np, itertools
from s22lib import *
n=int(sys.argv[1]); d=3; nstart=int(sys.argv[2]); seed=int(sys.argv[3]); mode=sys.argv[4]
torch.manual_seed(seed); D=d**n
singles=[(i,) for i in range(n)]
def dyads(X,Y):
    QX,RX=torch.linalg.qr(X); QY,RY=torch.linalg.qr(Y)
    U,s,Vh=torch.linalg.svd(RX@RY.conj().T)
    return QX@U, QY@Vh.conj().T, s
def rho(X,Y):
    x,y,s=dyads(X,Y)
    tot=0
    for k in range(2):
        f1=fvals(x[:,k:k+1],y[:,k:k+1],n,d,singles)
        tot=tot+s[k]**2*sum(f1)
    return tot/(s**2).sum()
res=[]
for st in range(nstart):
    p=torch.randn(4,D,2); p.requires_grad_(True)
    for lam in [3.,30.,300.,3000.,3e4,3e5]:
        opt=torch.optim.LBFGS([p],max_iter=300,line_search_fn='strong_wolfe',tolerance_grad=1e-12,tolerance_change=1e-15)
        def closure():
            opt.zero_grad()
            X=torch.complex(p[0],p[1]);Y=torch.complex(p[2],p[3])
            f0,s1,s2,_=stats(X,Y,n,d)
            obj = rho(X,Y) if mode=='max' else s1/f0
            loss=-(obj-lam*s2/f0); loss.backward(); return loss
        opt.step(closure)
    with torch.no_grad():
        X=torch.complex(p[0],p[1]);Y=torch.complex(p[2],p[3])
        f0,s1,s2,_=stats(X,Y,n,d); r=rho(X,Y).item(); _,_,s=dyads(X,Y)
        print(st,'S1/S=%.6f rho=%.6f S2/S=%.1e sv=%s'%((s1/f0).item(),r,(s2/f0).item(),(s/s[0]).tolist()),flush=True)
        torch.save(p.detach(),f'dy_{mode}_{n}_{seed}_{st}.pt')
