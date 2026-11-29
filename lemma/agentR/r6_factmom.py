"""Factorial moments F_j = E C(N,j): max and min over rank-2 C, vs N*; also P(N=n) point maxima."""
import numpy as np, sys
from rlib import *
from math import comb
k=int(sys.argv[1]); starts=int(sys.argv[2]); L=Law(k); ps=law_star(k)
for j in range(1,k+1):
    f=np.array([comb(n,j) for n in range(k+1)],float)
    mx,C=L.maximise(L.wdiag_from_f(f),starts=starts,seed=j,iters=80,tol=1e-11)
    mn,C2=L.maximise(L.wdiag_from_f(-f),starts=starts,seed=j,iters=80,tol=1e-11)
    print(f"F_{j}: max={mx:.9f} F*={f@ps:.9f} diff={mx-f@ps:+.1e}  min={-mn:.2e}   [F*_j = 3^-j(C(k,j)+C(k-1,j-1)) = {(comb(k,j)+comb(k-1,j-1))/3**j:.9f}]",flush=True)
for n in range(k+1):
    f=np.array([1.0 if m==n else 0 for m in range(k+1)])
    mx,C=L.maximise(L.wdiag_from_f(f),starts=starts,seed=10+n,iters=80,tol=1e-11)
    print(f"P(N={n}): max={mx:.6f}  P*={ps[n]:.6f}   law at max={np.round(L.law(C),4)}",flush=True)
