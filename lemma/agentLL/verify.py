# Exact identity checks: (1) Psi_s = W = W1 on exact slice dyads; (2) sector multipliers of W1 and Psi_s;
# (3) slice <=> pair-marginal supports orthogonal (checked on the exact family of fam.py).
import torch, itertools
from g1lib import Wop, sectors, pair_pen
from psv import Psi
torch.set_default_dtype(torch.float64); torch.manual_seed(5); n=3
def W1(Y):
    T=Y.reshape((3,)*(2*n)); I3=torch.eye(3,dtype=Y.dtype); out=T.clone()
    for i in range(n):
        tr=torch.diagonal(T,dim1=i,dim2=n+i).sum(-1)
        out=out-torch.movedim(torch.einsum('...,ab->...ab',tr,I3),(-2,-1),(i,n+i))
    return out.reshape(3**n,3**n)
idx_x=[i for i,w in enumerate(itertools.product(range(3),repeat=n)) if all(c<2 for c in w)]
idx_y=[i for i,w in enumerate(itertools.product(range(3),repeat=n)) if sum(c<2 for c in w)<=1]
x=torch.zeros(27,dtype=torch.complex128); y=x.clone()
x[idx_x]=torch.randn(len(idx_x),dtype=torch.complex128); y[idx_y]=torch.randn(len(idx_y),dtype=torch.complex128)
x/=x.norm(); y/=y.norm(); D=torch.outer(x,y.conj())
print('slice residual',pair_pen(D,n).item())
for s in [.5,2/3,.6]:
    print('s',s,'|Psi_s(D)-W(D)|',(Psi(D,n,s)-Wop(D,n)).abs().max().item(),' |W1(D)-W(D)|',(W1(D)-Wop(D,n)).abs().max().item())
M=torch.randn(27,27,dtype=torch.complex128); sec=sectors(M,n)
for K,MK in sec.items():
    k=len(K); r1=torch.vdot(MK.reshape(-1),W1(MK).reshape(-1))/torch.vdot(MK.reshape(-1),MK.reshape(-1))
    r2=torch.vdot(MK.reshape(-1),Psi(MK,n,.5).reshape(-1))/torch.vdot(MK.reshape(-1),MK.reshape(-1))
    r3=torch.vdot(MK.reshape(-1),Psi(MK,n,2/3).reshape(-1))/torch.vdot(MK.reshape(-1),MK.reshape(-1))
    if len(K)<=1 or K==(0,1) or K==(0,1,2): print('K',K,'W1 mult %.4f (1-3k=%d)'%(r1.real,1-3*k),'Psi_1/2 %.4f (2(-1/2)^k-1=%.4f)'%(r2.real,2*(-.5)**k-1),'Psi_2/3 %.4f'%r3.real)
