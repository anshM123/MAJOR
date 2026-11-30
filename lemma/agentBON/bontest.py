# (BON): sum_i ||Tr_i X||^2 - sum_{i<j} ||Tr_ij X||^2 <= ||X||_1^2 for all X.  sup over X = A B^dag of LHS/(|A|^2|B|^2)
import sys, itertools, numpy as np
from scipy.optimize import minimize
n, d, r, starts = map(int, sys.argv[1:5]); D = d**n
c3 = float(sys.argv[5]) if len(sys.argv) > 5 else 0.0
def ptr(T, J):
    for j in sorted(J, reverse=True):
        m = T.ndim//2; T = np.trace(T, axis1=j, axis2=j+m)
    return T
def embed(t, J):  # adjoint of ptr: t (x) I_J
    m = n - len(J); out = t
    for j in sorted(J):
        out = np.expand_dims(np.expand_dims(out, j), j + n if False else j)  # placeholder
    return None
levels = {1: 1.0, 2: -1.0, 3: c3}
Js = [(J, levels[len(J)]) for rr in (1, 2, 3) if rr <= n for J in itertools.combinations(range(n), rr) if levels[rr] != 0]
def G_of(X):
    # superoperator sum_J k_J (Tr_J^* Tr_J)(X) : Tr_J X tensored with identity on J
    T = X.reshape([d]*(2*n)); out = np.zeros_like(T)
    for J, kj in Js:
        t = ptr(T, J)
        # re-insert identities: build index strings
        rest = [a for a in range(n) if a not in J]
        letters = 'abcdefghijklmnop'; up = letters[:n]; lo = letters[n:2*n]
        tin = ''.join(up[a] for a in rest) + ''.join(lo[a] for a in rest)
        eyes = ','.join(up[a] + lo[a] for a in J)
        expr = tin + (',' + eyes if J else '') + '->' + up + lo
        out = out + kj*np.einsum(expr, t, *[np.eye(d)]*len(J))
    return out.reshape(D, D)
def f(z):
    M = D*r
    A = (z[:M]+1j*z[M:2*M]).reshape(D, r); B = (z[2*M:3*M]+1j*z[3*M:]).reshape(D, r)
    X = A@B.conj().T; G = G_of(X); a = np.vdot(A,A).real; b = np.vdot(B,B).real
    v = np.vdot(X, G).real/(a*b)
    gA = (G@B)/(a*b) - v*A/a; gB = (G.conj().T@A)/(a*b) - v*B/b
    return -v, -np.concatenate([2*gA.real.ravel(),2*gA.imag.ravel(),2*gB.real.ravel(),2*gB.imag.ravel()])
rng = np.random.default_rng(13); best = -9
for s in range(starts):
    res = minimize(f, rng.standard_normal(4*D*r), jac=True, method='L-BFGS-B', options={'maxiter':6000})
    best = max(best, -res.fun); print(f"start {s}: {-res.fun:.6f}", flush=True)
print(f"BON n={n} d={d} r={r} c3={c3}: sup (S1-S2+c3 S3)/||X||_1^2 = {best:.6f}")
