import torch, numpy as np
from crosslib import *
# check identity ||C||^2 - S1 + S2 - ... = sum_kl <x_k x y_l , x_l x y_k>, n=3 random rank2
n=3; d=3
X=torch.randn(27,2,dtype=CD); Y=torch.randn(27,2,dtype=CD)
tot=0
for k in range(n+1):
    sets=list(itertools.combinations(range(n),k))
    tot+=(-1)**k*sum(fvals(X,Y,n,d,sets))
rhs=sum(torch.vdot(cross(X[:,k],Y[:,l],n),cross(X[:,l],Y[:,k],n)) for k in range(2) for l in range(2))
print(tot.item(), rhs)
