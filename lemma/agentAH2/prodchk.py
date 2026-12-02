import numpy as np,sys
sys.path.insert(0,'.')
from gen import *
from data2 import parts
rng=np.random.default_rng(3)
c=lambda d:rng.standard_normal(d)+1j*rng.standard_normal(d)
mx=-9
for k in range(2000):
    M=[np.outer(c(3),c(3)) for _ in range(4)]; M=[X/np.linalg.norm(X) for X in M]
    sA,sB,sL,need=parts(*M); mx=max(mx,need-sA-sB)
    if k<5: print(np.round([sA,sB,sL,need,sA+sB-need],4))
print('max need-(sA+sB) on products',mx)
