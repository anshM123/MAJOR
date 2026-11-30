# check: Q via sectors == D+||.||^2 ; DCP block == Gram; reformulation Q(C,D1)=3<C_0,D1>-s1 on slice
import torch
from dlib import *
from exact_cex_float import C_tau
n=3
C=C_tau(0.05); x,y,s=svdframe(C)
D1=torch.outer(x[:,0],y[:,0].conj()); D2=torch.outer(x[:,1],y[:,1].conj())
M=dcp_block(x,y,n)
print('M',M)
print('Qsec D1,D2,cross',Qsec(D1,n).item(),Qsec(D2,n).item(),Qsec(D1,n,D2).item())
C0=site_apply(C,n,'QQQ')
print('Q(C,D1) sec',Qsec(C,n,D1).item(),' 3<C0,D1>-s1',(3*torch.vdot(C0.reshape(-1),D1.reshape(-1))-s[0]).item())
print('Q(C)',Qsec(C,n).item(),' 3||C0||^2-S',(3*(C0.abs()**2).sum()-(s**2).sum()).item())
sec=sectors(C,n); print('higher sector mass of C',sum((v.abs()**2).sum().item() for K,v in sec.items() if len(K)>=2))
