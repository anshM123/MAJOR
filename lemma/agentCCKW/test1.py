import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sys; import numpy as np
from lib import *; from roof import roof
d = int(sys.argv[1]); N = int(sys.argv[2]); rng = np.random.default_rng(int(sys.argv[3]))
worst = -9
for t in range(N):
    rk = rng.integers(1, 2*d+1)
    G = rng.standard_normal((2*d, rk)) + 1j*rng.standard_normal((2*d, rk)); rho = G @ G.conj().T; rho /= np.trace(rho).real
    L = lhs(rho, d); Tv = T(rho, d); R, _ = roof(rho, d, rng=rng)
    V = Tv - R
    worst = max(worst, L - V)
    if t < 8 or L > V + 1e-7: print(f'rank {rk}: LHS {L:.6f}  V>= {V:.6f}  T {Tv:.4f}  slack {V-L:.2e}')
print('max LHS - V:', worst)
