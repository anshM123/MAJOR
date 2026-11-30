import sys, numpy as np
from sclib import *
n, d, lam, starts = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4])
r = int(sys.argv[5]) if len(sys.argv) > 5 else 2
val, st, C = maximise(n, d, r=r, lam=lam, starts=starts)
print(f"n={n} d={d} r={r} lam={lam}: obj={val:.8f}  P(K=k)={np.round(st,8)}", flush=True)
np.save(f"C_n{n}_d{d}_r{r}_lam{int(lam)}.npy", C)
