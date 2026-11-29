# k=4 spot checks (matrix-free): does min_C rank-2 ratio match the witness value W(t) in the box?
# uniform t=1/2 is the open conjecture (expect min = 0 = W). Also a few random box points and one point outside.
import sys, time, numpy as np
sys.path.insert(0, '/home/user/MAJOR/lemma/ideaQ')
from qlib import *
m = Model(3, 4, dense=False)
rng = np.random.default_rng(4)
pts = [np.full(4, 0.5), np.full(4, 0.45), np.array([0.5, 0.3, 0.2, 0.1]), np.array([0.4, 0.4, 0.5, 0.1]), np.array([0.6, 0.1, 0.1, 0.1])]
for t in pts:
    t0 = time.time()
    v, C = min_ratio(m, t, r=2, restarts=12, rng=rng, maxiter=1500, return_C=True)
    print(f"k=4 t={np.round(t,3)} min={v:+.8f} W={witness_W(t):+.8f} diff={v-witness_W(t):+.2e} ({time.time()-t0:.0f}s)", flush=True)
