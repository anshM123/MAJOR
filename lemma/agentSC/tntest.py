# Trace-norm slice conjecture: if Tr_J X = 0 for |J|>=2 then sum_i ||Tr_i X||_2^2 <= ||X||_1^2.
# sup over X = A B^dag of T(X)/(||A||_F^2 ||B||_F^2)  (= T/||X||_1^2 at optimal factorisation), penalty on P>=2
import sys, numpy as np
from scipy.optimize import minimize
from sclib import sectors
n, d, r, starts = map(int, sys.argv[1:5]); D = d**n
def f(z, lam):
    M = D*r
    A = (z[:M]+1j*z[M:2*M]).reshape(D, r); B = (z[2*M:3*M]+1j*z[3*M:]).reshape(D, r)
    X = A@B.conj().T; cs = sectors(X, n, d, 2)
    a = np.vdot(A,A).real; b = np.vdot(B,B).real
    G = d*cs[1] - lam*cs[2]; F = np.vdot(X, G).real
    v = F/(a*b)
    gA = (G@B)/(a*b) - v*A/a; gB = (G.conj().T@A)/(a*b) - v*B/b
    return -v, -np.concatenate([2*gA.real.ravel(),2*gA.imag.ravel(),2*gB.real.ravel(),2*gB.imag.ravel()])
rng = np.random.default_rng(7); best = -1
for s in range(starts):
    z = rng.standard_normal(4*D*r)
    for lam in [0, 10, 100, 1000, 10000]:
        z = minimize(f, z, args=(lam,), jac=True, method='L-BFGS-B', options={'maxiter':5000}).x
    M = D*r; A = (z[:M]+1j*z[M:2*M]).reshape(D, r); B = (z[2*M:3*M]+1j*z[3*M:]).reshape(D, r)
    X = A@B.conj().T; cs = sectors(X, n, d, 2)
    tn = np.linalg.svd(X, compute_uv=False).sum()
    T = d*np.vdot(cs[1],cs[1]).real; hi = np.vdot(cs[2],cs[2]).real/np.vdot(X,X).real
    print(f"start {s}: T/||X||_1^2 = {T/tn**2:.6f}  P>=2 = {hi:.1e}  rank~{np.sum(np.linalg.svd(X,compute_uv=False)>1e-6*tn)}", flush=True)
    best = max(best, T/tn**2)
print(f"TN: n={n} d={d} r={r}: max = {best:.6f}")
