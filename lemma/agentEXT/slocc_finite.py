"""Finite local-SLOCC moves at Dicke-pair critical points: max over random g = (x)_j exp(s X_j) of r(orth(gU)) - r(U),
and a local maximisation of r over the whole SLOCC orbit (g in GL(2)^n) started at g = 1.
Shows the Dicke pairs are local maxima of r on their local-SLOCC orbit, although they are saddles of r."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ext import *
from scipy.optimize import minimize
from scipy.linalg import expm
rng = np.random.default_rng(11); d = 2
def dicke(n, k):
    v = np.zeros(2 ** n, complex)
    for S in itertools.combinations(range(n), k): v[sum(1 << (n - 1 - j) for j in S)] = 1
    return v / np.linalg.norm(v)
def rU(U, n):
    U = torch.as_tensor(U); Q_, _ = torch.linalg.qr(U.T); U = Q_.T
    S, S2, Q = SSQ_fast(U, n, d, om_c1(n)); return (-Q / torch.sqrt(S * S2)).item()
def act(gs, U, n):
    Y = U.reshape((2,) + (d,) * n)
    for j, g in enumerate(gs): Y = np.moveaxis(np.tensordot(g, Y, axes=([1], [1 + j])), 0, 1 + j)
    return Y.reshape(2, -1)
for n, k, l in [(3, 1, 2), (4, 1, 2), (5, 2, 3), (5, 1, 2), (6, 2, 3), (6, 3, 4)]:
    U = np.stack([dicke(n, k), dicke(n, l)]); r0 = rU(U, n)
    best = -1e9
    for s in [0.02, 0.1, 0.3, 0.6]:
        for trial in range(30):
            gs = [expm(s * (rng.standard_normal((2, 2)) + 1j * rng.standard_normal((2, 2)))) for j in range(n)]
            best = max(best, rU(act(gs, U, n), n) - r0)
    # local optimisation over the SLOCC orbit
    def f(p):
        p = p.reshape(n, 2, 2, 2); gs = [expm(p[j, 0] + 1j * p[j, 1]) for j in range(n)]
        return -rU(act(gs, U, n), n)
    res = minimize(f, 0.05 * rng.standard_normal(8 * n), method='Nelder-Mead', options={'maxiter': 4000, 'xatol': 1e-9, 'fatol': 1e-12})
    print(f'n={n} (D{k},D{l}): r = {r0:.8f}; max over 120 random finite SLOCC moves of r(gU) - r(U) = {best:+.2e}; '
          f'local max over the orbit from g=1: {-res.fun - r0:+.2e}', flush=True)
