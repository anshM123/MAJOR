# Cheap k=3 face check (replaces full bisection under heavy machine load): for s in a few values,
# evaluate min rank-2 ratio at t3 just below and just above 1/2 with t1=t2=s.
import sys, numpy as np
sys.path.insert(0, '/home/user/MAJOR/lemma/ideaQ')
from qlib import *
m = Model(3, 3)
rng = np.random.default_rng(12)
for s in [0.0, 0.4, 0.6]:
    for t3 in [0.49, 0.51]:
        v = min_ratio(m, [s, s, t3], r=2, restarts=6, rng=rng, maxiter=2000)
        print(f"s={s} t3={t3}: min={v:+.6e}  W={witness_W([s,s,t3]):+.6e}", flush=True)
