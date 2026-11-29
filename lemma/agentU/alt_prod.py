"""Heuristic search for a SINGLE-PRODUCT (non-covariant) Faisal certificate of an NPT 3x3 state.
Alternate: (J_L, Q) | (J_M, Q) | phi.  Each block step is an SDP (J = J_L (x) J_M is linear in the free factor).
Objective: minimise <phi|rho^Gamma|phi>, rho = C(uu^T), Tr rho = 1.  A negative value = NPT certified state.
Usage: python3 alt_prod.py k seed eps iters"""
import numpy as np, cvxpy as cp, sys, time
k = int(sys.argv[1]); seed = int(sys.argv[2]); eps = float(sys.argv[3]); iters = int(sys.argv[4])
d = 3; rng = np.random.default_rng(seed)
D = k * k * d * d
# permutation from (Ain Aout Bin Bout) to (Ain Bin Aout Bout)
perm = np.arange(D).reshape(k, d, k, d).transpose(0, 2, 1, 3).reshape(-1)
P = np.eye(D)[perm]      # row r of P picks old index perm[r]
u = np.zeros(k * k); u[[i * k + i for i in range(k)]] = 1
U = np.kron(u[:, None], np.eye(d * d))
def PTin(X):   # transpose both input systems; X on (Ain Bin | Aout Bout) as (k*k*9)
    return cp.partial_transpose(cp.partial_transpose(X, [k, k, d * d], 0), [k, k, d * d], 1)
def ptB(R):  # partial transpose on Bob output of 9x9
    return R.reshape(3, 3, 3, 3).transpose(0, 3, 2, 1).reshape(9, 9)
def step(Jfix, which, phi):
    X = cp.Variable((k * d, k * d), symmetric=True); Q = cp.Variable((D, D), symmetric=True)
    Jk = cp.kron(X, Jfix) if which == 'L' else cp.kron(Jfix, X)
    J = P @ Jk @ P.T
    rho = U.T @ J @ U
    W = ptB(np.outer(phi, phi))
    cons = [X >> 0, J + Q >> 0, J - Q >> 0, PTin(Q) >> 0, (J - Q) @ U == 0, cp.trace(rho) == 1]
    pr = cp.Problem(cp.Minimize(cp.trace(W @ rho)), cons)
    try: pr.solve(solver='CLARABEL')
    except Exception as ex: return None, None, 'err'
    if pr.status not in ('optimal', 'optimal_inaccurate'): return None, None, pr.status
    Xv = (X.value + X.value.T) / 2
    return Xv, (U.T @ (P @ np.kron(Xv, Jfix) @ P.T if which == 'L' else P @ np.kron(Jfix, Xv) @ P.T) @ U), pr.status
# covariant start, padded to middle dim k (embed C^3 in C^k)
b, e = -0.5, 1.0
F3 = np.eye(9).reshape(3, 3, 3, 3).transpose(0, 1, 3, 2).reshape(9, 9); u3 = np.eye(3).reshape(-1)
JL0 = np.eye(9) + b * F3; JM0 = np.eye(9) + e * np.outer(u3, u3)
def pad(J0):
    J = np.zeros((k * d, k * d)); idx = [a * d + o for a in range(3) for o in range(d)]
    J[np.ix_(idx, idx)] = J0
    for a in range(3, k):     # extra middle levels: small generic CP part
        J[a*d:(a+1)*d, a*d:(a+1)*d] = np.eye(d)
    return J
JL, JM = pad(JL0), pad(JM0)
if eps > 0:
    G1 = rng.normal(size=(k * d, k * d)); G2 = rng.normal(size=(k * d, k * d))
    JL = JL + eps * G1 @ G1.T / (k * d); JM = JM + eps * G2 @ G2.T / (k * d)
phi = np.zeros(9); phi[[0, 4, 8]] = 1 / np.sqrt(3)
best = np.inf; t0 = time.time()
for it in range(iters):
    for which in ('L', 'M'):
        Xv, rho, st = step(JM if which == 'L' else JL, which, phi)
        if Xv is None:
            print(f"it {it} {which}: {st}", flush=True); sys.exit(0)
        if which == 'L': JL = Xv
        else: JM = Xv
        w, V = np.linalg.eigh(ptB(rho)); phi = V[:, 0]
        best = min(best, w[0])
    print(f"it {it} min eig rho^Gamma = {w[0]:.6f}  Tr(F rho) = {np.trace(F3 @ rho):.5f}  t={time.time()-t0:.0f}s", flush=True)
    if w[0] < -1e-6:
        np.save(f'altprod_k{k}_s{seed}.npy', np.array([JL, JM], dtype=object), allow_pickle=True)
print("best", best)
