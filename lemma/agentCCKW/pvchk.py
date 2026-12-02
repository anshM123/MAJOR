import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from lib import T, lhs
from roof import roof
rng = np.random.default_rng(1); rk = rng.integers(1, 7)
G = rng.standard_normal((6, rk)) + 1j*rng.standard_normal((6, rk)); rho = G @ G.conj().T; rho /= np.trace(rho).real
np.save('pv_counter.npy', rho)
for K in (9, 12, 16):
    print(K, T(rho, 3) - roof(rho, 3, K=K, starts=10, rng=np.random.default_rng(K))[0])
print('sum C^2', lhs(rho, 3))
