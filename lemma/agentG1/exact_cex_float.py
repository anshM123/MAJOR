# float check of the exact family: lambda_min(G) vs tau, and SC value; plus n=4 padded check
import torch
from cplib import *
from verify import verify
from exact_cex import xi1,eta1,w,nu,mu
T=lambda v: torch.tensor([float(a) for a in v],dtype=CD)
xi1,eta1,w,nu,mu=map(T,(xi1,eta1,w,nu,mu))
e0=torch.tensor([1,0,0],dtype=CD); e1=torch.tensor([0,1,0],dtype=CD); kr=torch.kron
def C_tau(tau):
    x1=kr(e0,xi1)+tau*kr(e1,mu); y1=kr(e1,eta1)+tau*kr(e0,nu)
    return torch.outer(x1,y1.conj())/tau**2+2*torch.outer(kr(e1,w),kr(e0,w).conj())
if __name__=='__main__':
    for tau in [1e-4,1e-3,0.01,0.03,0.05,0.07,0.1,0.15,0.2,0.3]:
        r=verify(C_tau(tau),3)
        print('tau',tau,'s2/s1 %.2e'%(r['sv'][1]/r['sv'][0]),'slice %.1e'%r['max_rel_slice'],'lmin(G) %.6f'%r['eigG'][0],'2-S1/S %.4f'%r['SC_value'])
    print('limit value 1-248/243 =',1-248/243)
    pad=torch.zeros(3,3,dtype=CD); pad[0,1]=1
    r=verify(torch.kron(C_tau(0.01),pad),4); print('n=4 padded tau=0.01: slice %.1e lmin(G) %.6f'%(r['max_rel_slice'],r['eigG'][0]))
