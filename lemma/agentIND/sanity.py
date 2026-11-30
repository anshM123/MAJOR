"""sanity checks for indlib: q formulas vs the definition, KKT normals by finite differences, retraction."""
import numpy as np
from indlib import *

def q_def(C, N, t=0.5):
    tot = 0.0
    for K in subsets(N):
        J = [s for s in range(N) if s not in K]
        Xr = C.reshape([3] * 2 * N); rem = list(range(N))
        for s in sorted(J, reverse=True):
            i = rem.index(s); Xr = np.trace(Xr, axis1=i, axis2=len(rem) + i); rem.pop(i)
        tot += (-t) ** len(J) * np.sum(np.abs(Xr) ** 2)
    return tot

rng = np.random.default_rng(0)
for N in (2, 3):
    D = 3 ** N
    L = rng.normal(size=(D, 2)); R = rng.normal(size=(D, 2))
    C = L @ R.T
    print(N, "q_LR vs def:", q_LR(L, R, N) - q_def(C, N), " t=0.4:", q_LR(L, R, N, 0.4) - q_def(C, N, 0.4))
    X, _ = np.linalg.qr(rng.normal(size=(D, 2)))
    q1, Y = q_and_phiX(X, N)
    print(N, "q_and_phiX vs q_psd:", q1 - q_psd(X, N))
    # gradient check: d/de q(P(X + e H)) = <4 Phi(P) X, H> for H orthogonal to X
    H = rng.normal(size=(D, 2)); H -= X @ (X.T @ H)
    e = 1e-6
    Xp, _ = np.linalg.qr(X + e * H); Xm, _ = np.linalg.qr(X - e * H)
    fd = (q_and_phiX(Xp, N)[0] - q_and_phiX(Xm, N)[0]) / (2 * e)
    print(N, "grad check:", fd - np.sum(4 * Y * H))
# normals: finite differences of constraint values
N = 3; D = 27
X = rng.normal(size=(D, 2))
Nm = normals(X, N); c0 = constraints(X, N)
H = rng.normal(size=(D, 2)); e = 1e-6
fd = (constraints(X + e * H, N) - constraints(X - e * H, N)) / (2 * e)
print("normals check:", np.max(np.abs(fd - Nm.T @ H.reshape(-1, order='F'))))
# retraction from a random start (should reach a balanced plane)
for N in (3, 5):
    X = retract(rng.normal(size=(3 ** N, 2)), N, iters=60)
    print(N, "retract: max |constraint| =", np.max(np.abs(constraints(X, N))), " defect", strong_defect(X, N),
          " q =", q_and_phiX(X, N)[0])
