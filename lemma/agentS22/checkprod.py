import sys, torch, numpy as np
from prodtest import prodmax
n=int(sys.argv[2]); d=int(sys.argv[3])
p=torch.load(sys.argv[1]); X=torch.complex(p[0],p[1]).numpy(); Y=torch.complex(p[2],p[3]).numpy()
C=X@Y.conj().T; U,s,Vh=np.linalg.svd(C)
E=U[:,:2]; F=Vh[:2].conj().T
print("ranC  prodmax", prodmax(E,n,d,restarts=60)[0])
print("ranC* prodmax", prodmax(F,n,d,restarts=60)[0])
