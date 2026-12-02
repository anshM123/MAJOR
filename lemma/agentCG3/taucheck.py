"""Check: g(P_S) = 2^{|S|} (||tau_S||_1 - 2||tau_S||_op), tau_S = (Pi_S (x) Pi_S) Psi restricted to W_S,
Psi[(h1,h1'),(h2,h2')] = w_U[h1,h2] w_V[h1',h2'],  w_U = u0(x)u1 - u1(x)u0."""
import sys, os, itertools; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, torch
from core import *
rng = np.random.default_rng(11)
def site_basis(d, anti):
    if anti:
        out = []
        for a, b in itertools.combinations(range(d), 2):
            v = np.zeros((d, d)); v[a, b] = 1 / np.sqrt(2); v[b, a] = -1 / np.sqrt(2); out.append(v)
        return out
    return [np.outer(np.eye(d)[a], np.eye(d)[b]) for a in range(d) for b in range(d)]
for (n, d) in [(2, 2), (3, 2), (2, 3), (3, 3)]:
    U, V = frame_from(torch.tensor(rng.standard_normal(8 * d**n)), n, d); P = Pmats(U, V, n)
    u = U.reshape(2, -1).numpy(); v = V.reshape(2, -1).numpy(); N = d**n
    wU = np.outer(u[0], u[1]) - np.outer(u[1], u[0]); wV = np.outer(v[0], v[1]) - np.outer(v[1], v[0])
    err = 0
    for S in nonempty(n):
        # basis vectors of W_S as N x N matrices (u-index, v-index), built sitewise
        mats = [np.ones((1, 1))]
        for j in range(n):
            mats = [np.kron(m, s) for m in mats for s in site_basis(d, j in S)]
        B = np.array([m.reshape(-1) for m in mats]).T          # (N*N) x dimW, column = vec(W) with index (h,h')
        # tau[w,w'] = sum wU[h1,h2] W[h1,h1'] W'[h2,h2'] wV[h1',h2']  = (vec W)^T Psi (vec W')
        Psi = np.einsum('ac,bd->abcd', wU, wV).reshape(N * N, N * N)
        tau = B.T @ Psi @ B
        s = np.linalg.svd(tau, compute_uv=False)
        val = 2**len(S) * (s.sum() - 2 * s[0])
        err = max(err, abs(val - gval(P[S])))
    print(f'n={n} d={d}: max |tau-formula - g| = {err:.2e}')
