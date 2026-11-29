"""Conjecture M test: mu_k(t) := min_{rank C<=2} q_k(t,C)/|C|^2  vs  (1-2t)(1-t)^{k-1}."""
import numpy as np, sys, mc_lib
d=int(sys.argv[1]); k=int(sys.argv[2]); st=int(sys.argv[3])
rng=np.random.default_rng(d*10+k)
for t in [float(x) for x in sys.argv[4].split(",")]:
    best,res,unpack=mc_lib.minimise([d]*k,t,rng,starts=st)
    pr=(1-2*t)*(1-t)**(k-1)
    print(f'd={d} k={k} t={t}: mu={best[0]:.8e}  product={pr:.8e}  ratio={best[0]/pr:.6f}',flush=True)
