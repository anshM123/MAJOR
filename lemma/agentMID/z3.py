import sys,itertools,torch,numpy as np; sys.path.insert(0,'.'); from plib import *
Z=torch.load('middle_qhalf_zeros_n5.pt',weights_only=False)
def rho1(vecs,n,i):
    Ms=[v.reshape([3]*n).movedim(i,0).reshape(3,-1) for v in vecs]; return sum(M@M.conj().T for M in Ms)
for k,C in Z.items():
    n=5; U,S,Vh=torch.linalg.svd(C); print(k[-12:],'sv',S[:4].numpy())
    X=[U[:,0],U[:,1]]; Y=[Vh[0].conj(),Vh[1].conj()]
    print(' lambda3 ran',[torch.linalg.eigvalsh(rho1(X,n,i))[0].item() for i in range(n)])
    print(' lambda3 cor',[torch.linalg.eigvalsh(rho1(Y,n,i))[0].item() for i in range(n)])
    print(' pair flat ranks tol1e-8',[flat_rank(X,n,B) for B in itertools.combinations(range(n),2)])
    print(' pair flat sv (0,1)',torch.linalg.svdvals(torch.cat([v.reshape(9,-1) for v in X],1)).numpy())
