"""Test the sufficient condition (S): for every rank-2 projector P = |f><f| + |g><g|,
   <f| K_t(P) |f>  >=  mu_k(t)   (equivalently  T_ff + T_fg >= mu),
which implies M_k for PSD rank-2 C.  Minimise <f|K(P)|f> - mu over orthonormal (f,g)."""
import numpy as np, sys
from scipy.optimize import minimize
from nlib import Kmap, mu
d, k, t, starts = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4])
m = d**k
def unpack(p):
    Z = (p[:2*m] + 1j*p[2*m:]).reshape(m, 2); Q, _ = np.linalg.qr(Z); return Q
def obj(p):
    Q = unpack(p); P = Q @ Q.conj().T; f = Q[:, 0]
    return np.real(np.vdot(f, Kmap(P, d, k, t) @ f)) - mu(k, t)
rng = np.random.default_rng(int(1e6*t) + 7*k + d)
vals = []
for s in range(starts):
    r = minimize(obj, rng.standard_normal(4*m), method='L-BFGS-B', options={'maxiter': 3000, 'ftol': 1e-14, 'gtol': 1e-10})
    vals.append(r.fun)
print(f"d={d} k={k} t={t}: min <f|K(P)|f> - mu over {starts} starts:", np.round(sorted(vals), 7), "mu =", mu(k, t))
