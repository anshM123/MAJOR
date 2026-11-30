import numpy as np, sys, time
from ss_block import *
s=float(sys.argv[1]); ns=[int(x) for x in sys.argv[2].split(',')]
for n in ns:
    t=time.time(); T=tensors(n,s)
    MS,RS,F=ss_pencil(n,s,dicke_coeffs(n,n//2),T=T)
    ev,evd=ritz(MS,RS,F)
    print(f"s={s} n={n} D(n,{n//2}) SS-Ritz: top(defl) {evd.max():.5f}  min {ev.min():.5f}  cond(RS)={np.linalg.cond(RS):.1e} [{time.time()-t:.1f}s]",flush=True)
