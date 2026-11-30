# minimise r_{N,s}(UV^dagger) over complex rank-2 operators; save minimisers; report click law / structure
import numpy as np, sys, h4lib as h
from scipy.optimize import minimize
def make(N, s):
    D = 3**N
    def unpack(x):
        z = x[:4*D].reshape(D, 2, 2); U = z[..., 0]+1j*z[..., 1]
        z = x[4*D:].reshape(D, 2, 2); V = z[..., 0]+1j*z[..., 1]
        return U, V
    def f(x):
        U, V = unpack(x); C = U @ V.conj().T
        P = h.Phi(C, s, N); n2 = np.real(np.vdot(C, C)); qq = np.real(np.vdot(C, P)); r = qq/n2
        G = 2*(P - r*C)/n2                      # gradient wrt conj(C) direction (real inner product)
        gU = G @ V; gV = G.conj().T @ U
        g = np.concatenate([np.stack([gU.real, gU.imag], -1).reshape(-1), np.stack([gV.real, gV.imag], -1).reshape(-1)])
        return r, g
    return f, unpack
if __name__ == "__main__":
    N = int(sys.argv[1]); s = float(sys.argv[2]); starts = int(sys.argv[3])
    f, unpack = make(N, s); rng = np.random.default_rng(int(1000*s)+N)
    res = []
    for t in range(starts):
        x0 = rng.standard_normal(8*3**N)
        o = minimize(f, x0, jac=True, method='L-BFGS-B', options={'maxiter': 5000, 'gtol': 1e-12, 'ftol': 1e-15})
        U, V = unpack(o.x); C = U @ V.conj().T; C /= np.linalg.norm(C)
        P = h.click_law(C, N); ps = [np.real(np.vdot(T, T))/3 for T in [h.ptrace(C, [i], N) for i in range(N)]]
        res.append((o.fun, C)); print("N=%d s=%.2f r=%.8f  P(K)=%s  p_i=%s" % (N, s, o.fun, np.round(P, 4), np.round(ps, 4)), flush=True)
    res.sort(key=lambda z: z[0])
    np.save("minC_N%d_s%.2f.npy" % (N, s), np.array([c for _, c in res[:4]]))
