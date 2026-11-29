"""Numerical search for zeros of Q_4 on isotropic unit z, and whether they enlarge the zero-forced kernel of the
degree-6 certificate beyond the known families (w^4, w w X, GHZ3 w)."""
import numpy as np, sys, pickle
from scipy.optimize import minimize
sys.path.insert(0, '/home/user/MAJOR/lemma/agentD')
from lib import isotropize, Q_def
from exact4 import Exact

n = 4
rng = np.random.default_rng(int(sys.argv[1]) if len(sys.argv) > 1 else 0)


def f(p):
    z = isotropize(p[:81] + 1j * p[81:])
    return Q_def(z, n)


found = []
for trial in range(int(sys.argv[2]) if len(sys.argv) > 2 else 40):
    p0 = rng.standard_normal(162)
    r = minimize(f, p0, method='L-BFGS-B', options={'maxiter': 3000, 'ftol': 1e-15, 'gtol': 1e-12})
    z = isotropize(r.x[:81] + 1j * r.x[81:])
    found.append((r.fun, z))
    print('trial %d  min Q = %.3e' % (trial, r.fun), flush=True)
pickle.dump(found, open('zero_search4_%s.pkl' % (sys.argv[1] if len(sys.argv) > 1 else '0'), 'wb'))
