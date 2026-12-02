import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from vplane import Vq
from slib import V2, psi_of_sigma, rand_psi
rng = np.random.default_rng(0)
for t in range(4):
    G = rng.standard_normal((4, 3)) + 1j*rng.standard_normal((4, 3)); s = G @ G.conj().T; s /= np.trace(s).real
    P = psi_of_sigma(s, d=2)
    import slib
    # V2 over qubit B directly
    from scipy.optimize import minimize
    def f(x):
        e = x[:2]+1j*x[2:]; return -slib.V2e(P, e)
    print(Vq(s), -min(minimize(f, rng.standard_normal(4)).fun for _ in range(5)))
