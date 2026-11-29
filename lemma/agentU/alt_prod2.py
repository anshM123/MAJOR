"""Faster version of alt_prod.py: all index maps as sparse matrices acting on vec(.).
Usage: python3 alt_prod2.py k seed eps iters"""
import numpy as np, cvxpy as cp, scipy.sparse as sp, sys, time
k = int(sys.argv[1]); seed = int(sys.argv[2]); eps = float(sys.argv[3]); iters = int(sys.argv[4])
d = 3; rng = np.random.default_rng(seed); D = k * k * d * d; m = k * d
u = np.zeros(k * k); u[[i * k + i for i in range(k)]] = 1
U = np.kron(u[:, None], np.eye(d * d))
# index of (a,b,al,be) in J ordering (Ain Bin Aout Bout)
def jidx(a, b, al, be): return ((a * k + b) * d + al) * d + be
# Gamma_in permutation on vec (column-major vec in cvxpy: vec(X)[i + j*D] = X[i,j])
rows, cols = [], []
K9 = d * d
for r in range(D):
    for c in range(D):
        y, o = divmod(r, K9); x, p = divmod(c, K9)
        # QG[(x,o),(y,p)] = Q[(y,o),(x,p)]  -> QG[r', c'] with r' = x*K9+o, c' = y*K9+p
        rows.append((x * K9 + o) + (y * K9 + p) * D); cols.append(r + c * D)
PG = sp.csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(D * D, D * D))
def kron_map(Jfix, which):
    # vec(J) = A vec(X); J[(a,b,al,be),(a',b',al',be')] = XL[(a,al),(a',al')] * JM[(b,be),(b',be')]  (which='L')
    R, C, V = [], [], []
    nz = np.argwhere(np.abs(Jfix) > 1e-14)
    for (i1, j1) in nz:
        f = Jfix[i1, j1]
        for i0 in range(m):
            for j0 in range(m):
                if which == 'L': (a, al), (a2, al2), (b, be), (b2, be2) = divmod(i0, d), divmod(j0, d), divmod(i1, d), divmod(j1, d)
                else: (a, al), (a2, al2), (b, be), (b2, be2) = divmod(i1, d), divmod(j1, d), divmod(i0, d), divmod(j0, d)
                r = jidx(a, b, al, be); c = jidx(a2, b2, al2, be2)
                R.append(r + c * D); C.append(i0 + j0 * m); V.append(f)
    return sp.csr_matrix((V, (R, C)), shape=(D * D, m * m))
def ptB(R): return R.reshape(3, 3, 3, 3).transpose(0, 3, 2, 1).reshape(9, 9)
def Jof(X, Jfix, which):
    A = kron_map(Jfix, which); return (A @ X.reshape(-1, order='F')).reshape(D, D, order='F')
def step(Jfix, which, phi):
    X = cp.Variable((m, m), symmetric=True); Q = cp.Variable((D, D), symmetric=True)
    QG = cp.Variable((D, D), symmetric=True); J = cp.Variable((D, D), symmetric=True)
    A = kron_map(Jfix, which)
    W = ptB(np.outer(phi, phi)); rho = U.T @ J @ U
    cons = [cp.vec(J, order='F') == A @ cp.vec(X, order='F'), cp.vec(QG, order='F') == PG @ cp.vec(Q, order='F'),
            X >> 0, J + Q >> 0, J - Q >> 0, QG >> 0, (J - Q) @ U == 0, cp.trace(rho) == 1]
    pr = cp.Problem(cp.Minimize(cp.trace(W @ rho)), cons)
    try: pr.solve(solver='CLARABEL')
    except Exception as ex: return None, None, 'err ' + str(ex)[:80]
    if pr.status not in ('optimal', 'optimal_inaccurate'): return None, None, pr.status
    Xv = (X.value + X.value.T) / 2
    return Xv, U.T @ Jof(Xv, Jfix, which) @ U, pr.status
b, e = -0.5, 1.0
F3 = np.eye(9).reshape(3, 3, 3, 3).transpose(0, 1, 3, 2).reshape(9, 9); u3 = np.eye(3).reshape(-1)
def pad(J0):
    J = np.zeros((m, m)); J[:9, :9] = J0
    for a in range(3, k): J[a*d:(a+1)*d, a*d:(a+1)*d] = np.eye(d)
    return J
JL, JM = pad(np.eye(9) + b * F3), pad(np.eye(9) + e * np.outer(u3, u3))
if eps > 0:
    G1 = rng.normal(size=(m, m)); G2 = rng.normal(size=(m, m))
    JL = JL + eps * G1 @ G1.T / m; JM = JM + eps * G2 @ G2.T / m
phi = np.zeros(9); phi[[0, 4, 8]] = 1 / np.sqrt(3)
t0 = time.time(); best = np.inf
for it in range(iters):
    for which in ('L', 'M'):
        Xv, rho, st = step(JM if which == 'L' else JL, which, phi)
        if Xv is None: print(f"k{k} s{seed} eps{eps} it {it} {which}: {st}", flush=True); sys.exit(0)
        if which == 'L': JL = Xv
        else: JM = Xv
        w, V = np.linalg.eigh(ptB(rho)); phi = V[:, 0]; best = min(best, w[0])
    print(f"k{k} s{seed} eps{eps} it {it} lmin(rho^G)={w[0]:.6f} Tr(F rho)={np.trace(F3 @ rho):.5f} t={time.time()-t0:.0f}s", flush=True)
    if w[0] < -1e-6: np.save(f'altprod2_k{k}_s{seed}.npy', np.array([JL, JM]))
print(f"k{k} s{seed} eps{eps} best {best:.6f}")
