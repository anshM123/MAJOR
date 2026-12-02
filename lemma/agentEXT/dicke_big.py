"""max over Dicke pairs (D_k, D_l) of r, versus max_m r_GHZ(m), n = 3..9 (d = 2)."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ext import *
def dicke(n, k):
    v = np.zeros(2 ** n, complex)
    for S in itertools.combinations(range(n), k): v[sum(1 << (n - 1 - j) for j in S)] = 1
    return v / np.linalg.norm(v)
for n in range(3, 10):
    om = om_c1(n); best = (-9, None)
    for k in range(1, n):
        for l in range(k + 1, n):
            S, S2, Q = SSQ_fast(torch.tensor(np.stack([dicke(n, k), dicke(n, l)])), n, 2, om)
            v = (-Q / torch.sqrt(S * S2)).item()
            if v > best[0]: best = (v, (k, l))
    gh = max((r_ghz(m, m), m) for m in range(3, n + 1))
    print(f'n={n:2d}: max Dicke-pair r = {best[0]:.6f} at (D{best[1][0]},D{best[1][1]});  max_m r_GHZ(m) = {gh[0]:.6f} (m={gh[1]})', flush=True)
