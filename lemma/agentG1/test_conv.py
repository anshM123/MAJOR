# check: D(D1,D2) = <B(x1,y2),B(x2,y1)> (cross-product convention) and = sum_J (-1)^|J| <Tr_J D1, Tr_J D2>
import torch,itertools
from g1lib import *
from cplib import Kten
n=3; D=27; torch.manual_seed(1)
x,_=torch.linalg.qr(torch.randn(D,2,dtype=CD)); y,_=torch.linalg.qr(torch.randn(D,2,dtype=CD))
D1,D2=dyads(x,y)
g=Dform(D1,D2,n)
alt=sum((-1)**len(J)*torch.vdot(ptr(D1,J,n).reshape(-1),ptr(D2,J,n).reshape(-1)) for r in range(n+1) for J in itertools.combinations(range(n),r))
K=Kten(x,y,n) # K[:,k,l] = eps(x_k (x) y_l)
print(g,alt, torch.vdot(K[:,0,1],K[:,1,0]), torch.vdot(K[:,0,0],K[:,1,1]))
