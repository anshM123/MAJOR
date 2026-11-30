import torch,sys,itertools
from cplib import *
n=int(sys.argv[1]); X,Y=torch.load(sys.argv[2])
G=Gfast(X,Y,n,iso=False); e,V=torch.linalg.eigh(G)
L=V[:,0].reshape(2,2); C=X@L@Y.conj().T
print('eig',e.tolist()); print('L sv',torch.linalg.svdvals(L).tolist())
Ct=C.reshape((3,)*(2*n))
for r in range(n+1):
    for J in itertools.combinations(range(n),r):
        print(J, (ptrace(Ct,J,n).abs()**2).sum().item())
# singular values of C', local marginals
U,s,Vh=torch.linalg.svd(C); print('sv C',s[:3].tolist())
for i in range(n):
    TX=X.reshape((3,)*n+(2,)); r=marg(TX,(i,),n).reshape(3,2,3,2).diagonal(dim1=1,dim2=3).sum(-1)
    print('site',i,'X marg eig',torch.linalg.eigvalsh(r).tolist())
