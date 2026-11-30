"""Inspect the rank-1 nearest M=1 slice point for the pair example, m=2."""
import math, numpy as np, torch, itertools
from ctlib import *
from geo_pair import build
torch.set_num_threads(1)
m=2; e=0.5; n=4
U,V=build(m,e)
d,X,Y=geo_dist(U,V,n,1,1,starts=1,seed=1)
x=X[0].reshape(-1).numpy(); y=Y[0].reshape(-1).numpy()
# normalise phases: x ~ a u, y ~ b v
lab=lambda i: ''.join(str(t) for t in np.unravel_index(i,[3]*n))
print("dist^2",d)
for name,w in [("x",x),("y",y)]:
    idx=np.argsort(-np.abs(w))[:12]
    print(name, [(lab(i), np.round(w[i],3)) for i in idx])
