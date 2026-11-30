import numpy as np
from loclib import *
from points import *
from run3 import zero_modes
n=3; C=prodvec_point(n); X0,Y0=to_XY(C); pt=Point(X0,Y0,n); pt.build_A(); pt.analyse()
ev,Z,Zc,rs=zero_modes(pt)
lab=lambda r: ''.join(np.base_repr(r,3).zfill(n))
# find zero-mode subspace components: list entries of Cdot over all zero modes (union support)
Cds=pt.Cdot((pt.K@Zc).T)
tot=np.sum(abs(Cds)**2,axis=0)
idx=np.argwhere(tot>1e-8)
from collections import defaultdict
pat=defaultdict(float)
for r,c in idx: pat[(lab(r),lab(c))]+=tot[r,c]
print('support of non-sym zero modes (row,col):')
for k,v in sorted(pat.items()): print(' ',k,round(v,3))
