import numpy as np,sys
sys.path.insert(0,'.')
from lib import *
rng=np.random.default_rng(0)
for n in [1,2,3,4]:
    for s in [1,-1]:
        terms=[(1.,[PHI]*n),(s,[PSI]*n)]
        val,u,v=minimize(n,terms,restarts=10 if n<4 else 4,iters=400,rng=rng)
        print(n,s,val,(3/2)**0, flush=True)
