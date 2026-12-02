import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from adv import *
import lib
w = {S: 1.0 for S in lib.SUBS}
res = []
for seed in range(12):
    v, x = run(w, starts=1, seed=100+seed)
    U, V = frame_np(x); ga = lib.gall(U, V)
    # overlap of spans
    ov = np.linalg.svd(U.conj() @ V.T, compute_uv=False)
    # site marginal purities of span projectors
    print(f'{v:.2e}', ' '.join(f"{ga[S]:+.3f}" for S in lib.SUBS), ' overlaps', np.round(ov,3), flush=True)
    res.append(x)
np.save('g3_minimisers.npy', np.array(res))
