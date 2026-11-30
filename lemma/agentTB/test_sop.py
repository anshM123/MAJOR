import sys; sys.path.insert(0,'/home/user/MAJOR/lemma/agentDDE')
import torch, numpy as np, sop, ddelib as L
n,r,R=3,2,2; torch.manual_seed(0)
p=torch.randn(2,r,R,n,3,2); X=sop.make_X(p,n,r,R,False)
c,nr=sop.law_poly(X,n); print((c/nr).numpy())
z=torch.complex(p[...,0],p[...,1]); C=0
for a in range(r):
    u=0; v=0
    for K in range(R):
        uk=z[0,a,K,0]; vk=z[1,a,K,0]
        for i in range(1,n): uk=torch.kron(uk,z[0,a,K,i]); vk=torch.kron(vk,z[1,a,K,i])
        u=u+uk; v=v+vk
    C=C+torch.outer(u,v.conj())
C=C.numpy(); print(np.linalg.matrix_rank(C)); P,_=L.click_law(C,n); print(P)
