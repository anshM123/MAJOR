# best one-site product contraction rho_min(i) = min_{u,v} <x|B|x>/<x|N|x>, x = conj(u) (x) v, vs r(C), no-click average
import numpy as np, sys, h4lib as h
from scipy.optimize import minimize
def rho_min(B, Nm, rng, starts=40):
    def f(z):
        u = z[0:3]+1j*z[3:6]; v = z[6:9]+1j*z[9:12]
        x = np.kron(u.conj(), v)
        return np.real(x.conj()@B@x)/max(np.real(x.conj()@Nm@x), 1e-300)
    best = np.inf
    for t in range(starts):
        o = minimize(f, rng.standard_normal(12), method='BFGS'); best = min(best, o.fun)
    return best
if __name__ == "__main__":
    s = float(sys.argv[2]); N = int(sys.argv[1]); rng = np.random.default_rng(5)
    Cs = np.load("minC_N%d_s%.2f.npy" % (N, s))
    for C in Cs[:3]:
        r = h.ratio(C, s, N); out = []
        for i in range(N):
            B, Nm = h.BN(C, i, N, s); g = h.gam
            p = np.real(g@Nm@g)/(3*np.real(np.trace(Nm)))
            rT = np.real(g@B@g)/np.real(g@Nm@g)
            Q = np.eye(9) - np.outer(g, g)/3
            avgQ = np.real(np.trace(Q@B))/np.real(np.trace(Q@Nm))
            out.append("site%d p=%.4f r(T)=%.4f avgQ-r=%.2e rho_min-r=%.2e" % (i, p, rT, avgQ-r, rho_min(B, Nm, rng)-r))
        print("N=%d s=%.2f r=%.6f | " % (N, s, r) + " | ".join(out), flush=True)
