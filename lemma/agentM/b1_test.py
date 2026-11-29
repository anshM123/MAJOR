import sys,numpy as np
from mlib import *
d,k,starts=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3])
rng=np.random.default_rng(1)
F=Form(d,k)
for j in range(1,k):
    v,x=F.minimize(wB(k,j),rng,starts=starts)
    print(f'd={d} k={k} B_{j}: min {v:.10f}  bound {Bbound(k,j):.10f}  diff {v-Bbound(k,j):.3e}  a={np.round(F.avec(F.C_of(x)),5)}',flush=True)
