import numpy as np
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentSTI")
from sti import *
rng=np.random.default_rng(1)
# known values
C=from_vecs([ket('00'),ket('11')],[ket('00'),ket('11')],2); print('GHZ2+',Rn(C), 0.52)
C=from_vecs([ket('00'),ket('11')],[ket('00'),-ket('11')],2); print('GHZ2-',Rn(C), 0.2)
C=from_vecs([ket('000'),ket('111')],[ket('000'),ket('111')],3); print('GHZ3',Rn(C), 19/125)
# equality
for n in (1,2,3):
    a=[rand_unit(rng) for _ in range(n-1)]
    p1=rand_unit(rng);p2=rand_unit(rng);p2-=np.vdot(p1,p2)*p1;p2/=np.linalg.norm(p2)
    P=np.outer(p1,p1.conj())+np.outer(p2,p2.conj())
    M=P
    for v in a: M=np.kron(M,np.outer(v,v.conj()))
    C=M.reshape((3,)*(2*n)); print('eq n',n,Rn(C)/mu(n))
# identity 12: exact via polarisation and MC
for n in (2,3):
  for trial in range(2):
    u=[rng.standard_normal(3**n)+1j*rng.standard_normal(3**n) for _ in range(2)]
    v=[rng.standard_normal(3**n)+1j*rng.standard_normal(3**n) for _ in range(2)]
    C=from_vecs(u,v,n)
    for i in range(n):
        e=np.eye(3)
        Ckl=[[contract(C,i,e[k],e[l]) for l in range(3)] for k in range(3)]
        Ex=(sum(q(Ckl[k][l]) for k in range(3) for l in range(3)) - q(ptrace(C,i))/3)/8
        En=(sum(nrm2(Ckl[k][l]) for k in range(3) for l in range(3)) - nrm2(ptrace(C,i))/3)/8
        lhs=8*Ex-q(ptrace(C,i))/15
        p=nrm2(ptrace(C,i))/nrm2(C)
        # MC
        N=20000; sq=0; sn=0
        for _ in range(N):
            x,y=haar_pair(rng); CU=contract(C,i,x,y); sq+=q(CU); sn+=nrm2(CU)
        print(n,i,'q',q(C),'exactE',lhs,'MC',8*sq/N-q(ptrace(C,i))/15,'| norm',nrm2(C)*(1-p/3),8*En,8*sn/N)
