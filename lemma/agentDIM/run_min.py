import numpy as np, sys
from dimlib import *
n=int(sys.argv[1]); nseed=int(sys.argv[2])
best=None
for sd in range(nseed):
    C,f=minimise(n,seed=sd,iters=5000)
    print(n,sd,f,flush=True)
    np.save(f'min_n{n}_s{sd}.npy',C)
