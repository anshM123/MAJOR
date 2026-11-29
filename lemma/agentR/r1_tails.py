"""Task 1: a_m(k) = max over rank-2 C of P(N >= m), d=3; compare with N* = Bern(2/3)+Bin(k-1,1/3)."""
import numpy as np, sys, time
from rlib import *
k=int(sys.argv[1]); starts=int(sys.argv[2]); L=Law(k)
ps=law_star(k); ts=tails(ps)
print(f"k={k} law N* = {np.round(ps,6)}  tails* = {np.round(ts,6)}")
for m in range(1,k+1):
    f=[1.0 if n>=m else 0.0 for n in range(k+1)]
    t0=time.time()
    val,C=L.maximise(L.wdiag_from_f(f),starts=starts,seed=m,iters=int(sys.argv[3]) if len(sys.argv)>3 else 200,tol=1e-11)
    p=L.law(C); sv=np.linalg.svd(C,compute_uv=False)[:3]
    print(f"m={m}: a_m={val:.9f}  P(N*>=m)={ts[m]:.9f}  diff={val-ts[m]:+.2e}  law={np.round(p,5)} sv={np.round(sv,4)} ({time.time()-t0:.0f}s)",flush=True)
    np.save(f"r1_k{k}_m{m}.npy",C)
