"""Is TN rank-free?  minimise [q_t(C) - (1-t)^{n-1}(||C||^2 - t||C||_1^2)] / ||C||^2 over C of rank <= k."""
import sys; sys.path.insert(0, "/home/user/MAJOR/lemma/agentSCOUT")
import numpy as np
from scipy.optimize import minimize
from scout import *
def Wop(C, n, t):
    X = C.reshape((3,)*(2*n)).copy()
    for j in range(n):
        T = np.trace(X, axis1=j, axis2=n+j)
        T = np.expand_dims(np.expand_dims(T, j), n+j)
        X = X - t*T*np.eye(3).reshape([3 if k in (j, n+j) else 1 for k in range(2*n)])
    return X.reshape(3**n, 3**n)
def obj(x, n, k, t):
    D = 3**n
    z = x[:2*D*k].reshape(2, D, k); w = x[2*D*k:].reshape(2, D, k)
    U = z[0]+1j*z[1]; V = w[0]+1j*w[1]
    C = U@V.conj().T
    N2 = np.vdot(C, C).real
    WC = Wop(C, n, t); q = np.vdot(C, WC).real
    u, s, vh = np.linalg.svd(C, full_matrices=False)
    r = (s > 1e-12*s[0]).sum(); nuc = s.sum(); Pol = u[:, :r]@vh[:r]
    a = (1-t)**(n-1)
    f = q - a*(N2 - t*nuc**2)
    # gradient wrt C (as d f = 2 Re <G, dC>)
    G = WC - a*C + a*t*nuc*Pol
    val = f/N2; Gn = (G - val*C)/N2
    gU = 2*(Gn@V); gV = 2*(Gn.conj().T@U)
    g = np.concatenate([gU.real.ravel(), gU.imag.ravel(), gV.real.ravel(), gV.imag.ravel()])
    # reorder to match x layout (z[0]=Re U, z[1]=Im U, w[0]=Re V, w[1]=Im V)
    return val, g
if __name__ == "__main__":
  rng = np.random.default_rng(0)
  for n in (2, 3):
      for t in (0.4, 0.5):
          for k in (2, 3, 9):
              best = np.inf
              for trial in range(6 if n == 2 else 3):
                  D = 3**n; x0 = rng.standard_normal(4*D*k)
                  res = minimize(obj, x0, args=(n, k, t), jac=True, method='L-BFGS-B', options=dict(maxiter=3000))
                  best = min(best, res.fun)
              print(f"n={n} t={t} rank<={k}: min TN slack/||C||^2 = {best:+.6f}", flush=True)
