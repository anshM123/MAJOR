# slice with an untraced auxiliary factor U: C on U (x) (C^d)^n, rank <= r, Tr_J C = 0 for J subset [n], |J|>=2.
# maximise sum_i ||Tr_i C||^2 / ||C||^2 (i in [n]).  Implemented as n+1 sites, aux = site 0 of dim du; sectors only over sites 1..n
import sys, numpy as np
from scipy.optimize import minimize
n, d, du, r, starts = map(int, sys.argv[1:6])
dims = [du] + [d]*n; m = n+1; Dt = du*d**n
def E(T, j, dj):
    tr = np.trace(T, axis1=j, axis2=j+m)/dj
    out = np.expand_dims(np.expand_dims(tr, j), j+m)
    eye = np.eye(dj).reshape([dj if a in (j, j+m) else 1 for a in range(2*m)])
    return out*eye
def comps(C):
    T = C.reshape(dims+dims); cs = [T, np.zeros_like(T), np.zeros_like(T)]
    for j in range(1, m):
        new = [np.zeros_like(T) for _ in range(3)]
        for k, Z in enumerate(cs):
            EZ = E(Z, j, d); new[k] += Z-EZ; new[min(k+1,2)] += EZ
        cs = new
    return [c.reshape(Dt, Dt) for c in cs]
def f(z, lam):
    M = Dt*r
    X = (z[:M]+1j*z[M:2*M]).reshape(Dt, r); Y = (z[2*M:3*M]+1j*z[3*M:]).reshape(Dt, r)
    C = X@Y.conj().T; cs = comps(C); N = np.vdot(C,C).real
    G = d*cs[1] - lam*cs[2]; v = np.vdot(C,G).real/N
    W = (G - v*C)/N; gX = W@Y; gY = W.conj().T@X
    return -v, -np.concatenate([2*gX.real.ravel(),2*gX.imag.ravel(),2*gY.real.ravel(),2*gY.imag.ravel()])
rng = np.random.default_rng(3); best = -1
for s in range(starts):
    z = rng.standard_normal(4*Dt*r)
    for lam in [0, 20, 200, 2000]:
        z = minimize(f, z, args=(lam,), jac=True, method='L-BFGS-B', options={'maxiter':4000}).x
    M = Dt*r; X = (z[:M]+1j*z[M:2*M]).reshape(Dt, r); Y = (z[2*M:3*M]+1j*z[3*M:]).reshape(Dt, r)
    C = X@Y.conj().T; cs = comps(C); N = np.vdot(C,C).real
    T = d*np.vdot(cs[1],cs[1]).real/N; p2 = np.vdot(cs[2],cs[2]).real/N
    print(f"start {s}: T/N = {T:.6f}, P>=2 = {p2:.1e}", flush=True); best = max(best, T)
print(f"aux: n={n} d={d} du={du} r={r}: max T/||C||^2 = {best:.6f}")
