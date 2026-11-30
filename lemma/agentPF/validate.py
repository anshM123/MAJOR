# Validate the relaxation constraints (relax2.py) on PHYSICAL operators: compute level-summed 4x4 sector Gram
# matrices M_k[(ab),(cd)] = <x_a y_b^dag, P_k(x_c y_d^dag)> and check vertex PT tests + descent constraints.
import torch, numpy as np, glob, sys
from dlib import *
from relax2 import ek, descent_coef, FUN
def levels(C,n):
    x,y,s=svdframe(C); dy=[(a,b) for a in range(2) for b in range(2)]
    secs=[sectors(torch.outer(x[:,a],y[:,b].conj()),n) for a,b in dy]
    M=np.zeros((n+1,4,4),dtype=complex)
    for K in secs[0]:
        for i in range(4):
            for j in range(4):
                M[len(K),i,j]+=complex(torch.vdot(secs[i][K].reshape(-1),secs[j][K].reshape(-1)))
    return M
def PT(A):  # partial transpose on 2nd logical factor, basis |ab>, index 2a+b
    return A.reshape(2,2,2,2).transpose(0,3,2,1).reshape(4,4)
def check(C,n,tag):
    M=levels(C,n); worst=[]
    for j in range(n+1):
        T=sum(ek(n,j,k)*M[k] for k in range(n+1)); worst.append(np.linalg.eigvalsh(PT(T)).min())
    wd=[]
    for name,f in FUN.items():
        m=len(f)-1
        if m>n: continue
        for j in range(n-m+1):
            T=sum(descent_coef(n,m,j,f,k)*M[k] for k in range(n+1)); wd.append(np.linalg.eigvalsh(T).min())
    print('%-40s n=%d min vertex-PT eig %.2e  min descent eig %.2e  sumM=I err %.1e'%(tag,n,min(worst),min(wd),abs(M.sum(0)-np.eye(4)).max()))
if __name__=='__main__':
    from exfam import fam
    check(fam(0.0005,0.05,2),2,'exfam n2'); check(fam(0.02,0.2,3),3,'exfam n3')
    for f in sorted(glob.glob('../agentDCP/pts/es_*n3*.pt'))[:4]+sorted(glob.glob('../agentDCP/pts/*n4*.pt'))[:2]:
        n=int(f.split('_n')[1][0]); check(torch.load(f),n,f.split('/')[-1][:38])
    torch.manual_seed(0)
    for n in [2,3]:
        X=torch.randn(3**n,2,dtype=CD); Y=torch.randn(3**n,2,dtype=CD); check(X@Y.conj().T,n,'random (off-slice) rank 2')
