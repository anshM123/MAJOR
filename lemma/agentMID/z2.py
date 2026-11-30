import sys,itertools,torch,numpy as np; sys.path.insert(0,'.'); from plib import *
Z=torch.load('middle_qhalf_zeros_n5.pt',weights_only=False)
def lsupp(vecs,n,i):
    Ms=[v.reshape([3]*n).movedim(i,0).reshape(3,-1) for v in vecs]
    rho=sum(M@M.conj().T for M in Ms); e,V=torch.linalg.eigh(rho); return V[:,1:]  # top-2
for k,C in Z.items():
    n=5; U,S,Vh=torch.linalg.svd(C); X=[U[:,0],U[:,1]]; Y=[Vh[0].conj(),Vh[1].conj()]
    print('==',k.split(':')[1])
    for i in range(n):
        P=lsupp(X,n,i); Q=lsupp(Y,n,i)
        sv=torch.linalg.svdvals(P.conj().T@Q)
        print(' site',i,'cos principal angles ran/coran supp',sv.numpy().round(5), ' P basis |entries|',P.abs().numpy().round(3).T.tolist())
