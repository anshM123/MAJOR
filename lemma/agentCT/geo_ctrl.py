"""Control: site-product rank-one C = (x)u_i v_i^dag (pure marginals). One-sided cut gives
dist^2 = P(Bin(n, |<u_i,v_i>|^2) > M) (= P(#u-hits > M)).  Compare with the optimiser.  usage: n eps M r"""
import sys, math, numpy as np, torch
from ctlib import *
n=int(sys.argv[1]); e=float(sys.argv[2]); M=int(sys.argv[3]); r=int(sys.argv[4]); torch.set_num_threads(1)
u=[math.sqrt(1-e),math.sqrt(e),0]; v=[0,math.sqrt(e),math.sqrt(1-e)]   # <u,v> = e
U=product_state([u]*n); V=product_state([v]*n)
P=click_law(U,V,n) if n<=6 else None
hit=e*e; onesided=sum(math.comb(n,k)*hit**k*(1-hit)**(n-k) for k in range(M+1,n+1))
d,X,Y=geo_dist(U,V,n,M,r,starts=2,seed=n,verbose=True)
print("CTRL n=%d eps=%.3f M=%d r=%d P(K>M)=%s one-sided cut dist^2=%.5f optimiser dist^2=%.5f"%(n,e,M,r,None if P is None else "%.5f"%P[M+1:].sum(),onesided,d),flush=True)
