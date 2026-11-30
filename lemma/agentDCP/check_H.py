# check the pencil identity  Q(aD1+bD2) = 2(|a|^2 beta1+|b|^2 beta2) + 3||P1(aD1-bD2)||^2 + H1 |a+b/rho|^2  on slice points
import torch,sys,glob
from dlib import *
from examples import EXAMPLES
def P1norm2(Z,n):
    sec=sectors(Z,n); return sum((v.abs()**2).sum() for K,v in sec.items() if len(K)==1).item()
def chk(name,C,n,trials=3):
    x,y,s=svdframe(C); rho=(s[1]/s[0]).item(); D1=torch.outer(x[:,0],y[:,0].conj()); D2=torch.outer(x[:,1],y[:,1].conj())
    M=dcp_block(x,y,n); b1,b2=(M[0,0].real-1).item(),(M[1,1].real-1).item(); H1=sector_data(C,n)['H1']
    err=0
    for _ in range(trials):
        a,b=torch.randn(2,dtype=CD)
        lhs=Qsec(a*D1+b*D2,n).real.item()
        rhs=2*(abs(a)**2*b1+abs(b)**2*b2)+3*P1norm2(a*D1-b*D2,n)+H1*abs(a+b/rho)**2
        err=max(err,abs(lhs-rhs)/(abs(lhs)+1))
    print('%-26s rho=%.3f max rel err %.1e'%(name,rho,err))
for name,f,n in EXAMPLES:
    if n<=4: X,Y=f(); chk(name,X@Y.conj().T,n)
for fn in sorted(glob.glob('pts/test_n3*.pt'))[:4]: chk(fn[4:30],torch.load(fn),3)
