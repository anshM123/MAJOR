import torch,sys,itertools
from cplib import *
n=int(sys.argv[1])
for f in sys.argv[2:]:
    p=torch.load(f); X=torch.complex(p[0],p[1]);Y=torch.complex(p[2],p[3])
    C=X@Y.conj().T; U,s,Vh=torch.linalg.svd(C); x=U[:,:2]; y=Vh[:2].conj().T; s=s[:2]
    G=Gfast(x,y,n,iso=False); e,V=torch.linalg.eigh(G)
    L=V[:,0].reshape(2,2)
    print(f,'s',(s/s.norm()).tolist(),'eigG',(e/e.sum()).tolist())
    print('  null L (in SVD frame)',[[complex(round(z.real,3),round(z.imag,3)) for z in row] for row in L.tolist()])
    for nm,Z in (('X',x),('Y',y)):
        T=Z.reshape((3,)*n+(2,))
        print('  ',nm,'site marg eig',[[round(v,4) for v in torch.linalg.eigvalsh(marg(T,(i,),n).reshape(3,2,3,2).diagonal(dim1=1,dim2=3).sum(-1)).tolist()] for i in range(n)])
