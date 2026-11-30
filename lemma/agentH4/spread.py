# s-model: among (near-)exact minimisers (ratio = 1-2s), how spread can the click profile be?  minimise sum p_i^2
import numpy as np, sys, h4lib as h
from scipy.optimize import minimize
N = int(sys.argv[1]); s = float(sys.argv[2]); mu = float(sys.argv[3]); D = 3**N; rng = np.random.default_rng(11)
def unpack(x):
    z = x.reshape(2, D, 2, 2); U = z[0, ..., 0]+1j*z[0, ..., 1]; V = z[1, ..., 0]+1j*z[1, ..., 1]; return U @ V.conj().T
def stats(C):
    ps = np.array([np.real(np.vdot(T, T))/3 for T in [h.ptrace(C, [i], N) for i in range(N)]]); return h.ratio(C, s, N), ps
def F(x):
    C = unpack(x); C = C/np.linalg.norm(C); r, ps = stats(C)
    return np.sum(ps**2) + mu*(r-(1-2*s))**2
for t in range(3):
    o = minimize(F, rng.standard_normal(8*D), method='L-BFGS-B', options={'maxiter': 30000})
    C = unpack(o.x); C /= np.linalg.norm(C); r, ps = stats(C)
    print("N=%d mu=%g r-l=%.2e sum p^2=%.4f (uniform %.4f) max p=%.4f p=%s" % (N, mu, r-(1-2*s), np.sum(ps**2), (2/3)**2/N, ps.max(), np.round(ps, 4)), flush=True)
