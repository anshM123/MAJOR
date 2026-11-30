# for saved point with (near-)equal singular values: min/max of rho over U(2) basis choices
import sys, torch
from s22lib import *
n=int(sys.argv[1]); f=sys.argv[2]; d=3
p=torch.load(f); X=torch.complex(p[0],p[1]); Y=torch.complex(p[2],p[3])
QX,RX=torch.linalg.qr(X); QY,RY=torch.linalg.qr(Y); U,s,Vh=torch.linalg.svd(RX@RY.conj().T)
x0=QX@U; y0=QY@Vh.conj().T
singles=[(i,) for i in range(n)]
def rho(W):
    x=x0@W; y=y0@W   # equal-s approximation
    tot=0
    for k in range(2):
        tot=tot+sum(fvals(x[:,k:k+1],y[:,k:k+1],n,d,singles))
    return tot/2
best=[]
for sgn in [1,-1]:
    th=torch.randn(4,requires_grad=True); opt=torch.optim.Adam([th],lr=0.05)
    for it in range(800):
        a,b,c,g=th
        W=torch.stack([torch.stack([torch.cos(a)*torch.exp(1j*b),-torch.sin(a)*torch.exp(-1j*c)]),torch.stack([torch.sin(a)*torch.exp(1j*c),torch.cos(a)*torch.exp(-1j*b)])])
        r=rho(W.to(torch.complex128)); opt.zero_grad(); (sgn*r).backward(); opt.step()
    best.append(r.item())
print('sv',s.tolist(),'min rho over U(2)',best[0],'max',best[1])
