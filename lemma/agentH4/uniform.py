# s-model: can an exact minimiser (ratio 1-2s, K<=1) have a UNIFORMLY distributed single click, p_i = 2/(3N)?
import numpy as np, sys, h4lib as h
from scipy.optimize import minimize
N = int(sys.argv[1]); s = float(sys.argv[2]); lam = 50.0; D = 3**N
rng = np.random.default_rng(3)
def unpack(x):
    z = x.reshape(2, D, 2, 2); U = z[0, ..., 0]+1j*z[0, ..., 1]; V = z[1, ..., 0]+1j*z[1, ..., 1]; return U @ V.conj().T
def F(x):
    C = unpack(x); C = C/np.linalg.norm(C)
    ps = np.array([np.real(np.vdot(T, T))/3 for T in [h.ptrace(C, [i], N) for i in range(N)]])
    return h.ratio(C, s, N) + lam*np.sum((ps - 2/(3*N))**2)
best = None
for t in range(4):
    o = minimize(F, rng.standard_normal(8*D), method='L-BFGS-B', options={'maxiter': 20000})
    C = unpack(o.x); C /= np.linalg.norm(C)
    ps = [np.real(np.vdot(T, T))/3 for T in [h.ptrace(C, [i], N) for i in range(N)]]
    print("N=%d s=%.2f r=%.6f (target %.3f) p_i=%s P(K)=%s" % (N, s, h.ratio(C, s, N), 1-2*s, np.round(ps, 4), np.round(h.click_law(C, N), 4)), flush=True)
    if best is None or o.fun < best[0]: best = (o.fun, C)
np.save("unifC_N%d_s%.2f.npy" % (N, s), best[1])
