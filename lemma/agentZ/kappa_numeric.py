"""Numerical estimate (floating point, local search, NOT a certificate) of

    kappa_N = min { q_N(J) / ||J||_F^2 : J real skew of rank two on (R^3)^{(x)N} },

which by Z.md Theorem 1 is exactly lim_m lambda_min(A_N | H_m) / m^2.  q_N(u^v) uses partial traces:
Tr_S(u v^T)_{ij} = sum_a u_{ai} v_{aj} = (U^T V)_{ij} after moving the copies in S to the front.
Also prints the padding upper bound 2^{1-N} (J_{01} (x) |0><0|^{(x)(N-1)}) and the GHZ-type skew plane values.
"""
import numpy as np, itertools, sys
from scipy.optimize import minimize

def subsets(N):
    for k in range(N + 1):
        for S in itertools.combinations(range(N), k):
            yield S

def make_q(N):
    perms = []
    for S in subsets(N):
        perm = list(S) + [i for i in range(N) if i not in S]
        perms.append((perm, len(S)))
    def q_and_grad(u, v):
        tot = 0.0; gu = np.zeros_like(u); gv = np.zeros_like(v)
        for perm, k in perms:
            inv = np.argsort(perm)
            U = u.reshape([3] * N).transpose(perm).reshape(3 ** k, -1)
            V = v.reshape([3] * N).transpose(perm).reshape(3 ** k, -1)
            T = U.T @ V - V.T @ U
            c = (-0.5) ** k
            tot += c * np.sum(T * T)
            GU = -4 * V @ T; GV = 4 * U @ T
            gu += c * GU.reshape([3] * N).transpose(inv).reshape(-1)
            gv += c * GV.reshape([3] * N).transpose(inv).reshape(-1)
        return tot, gu, gv
    return q_and_grad

def ratio_fun(N):
    qg = make_q(N)
    n = 3 ** N
    def f(z):
        u, v = z[:n], z[n:]
        q, gu, gv = qg(u, v)
        uu, vv, uv = u @ u, v @ v, u @ v
        nJ = 2 * (uu * vv - uv * uv)
        gnu = 2 * (2 * vv * u - 2 * uv * v); gnv = 2 * (2 * uu * v - 2 * uv * u)
        r = q / nJ
        return r, np.concatenate([(gu - r * gnu) / nJ, (gv - r * gnv) / nJ])
    return f, qg

def main():
    rng = np.random.default_rng(7)
    Nmax = int(sys.argv[1]) if len(sys.argv) > 1 else 7
    for N in range(1, Nmax + 1):
        n = 3 ** N
        f, qg = ratio_fun(N)
        best = np.inf; bestz = None
        starts = 12 if N <= 5 else 6
        for s in range(starts):
            if s % 3 == 0:
                z0 = rng.normal(size=2 * n)
            elif s % 3 == 1:   # near a qubit-supported / product start
                e0 = np.zeros(3); e0[0] = 1
                u0 = np.array([1.0]); v0 = np.array([1.0])
                z0 = rng.normal(size=2 * n) * 0.3
                z0[:n] += np.kron(np.eye(3)[0], np.ones(3 ** (N - 1)) / 3 ** ((N - 1) / 2))
                z0[n:] += np.kron(np.eye(3)[1], np.ones(3 ** (N - 1)) / 3 ** ((N - 1) / 2))
            else:              # near GHZ-type pair
                g0 = np.zeros(n); g1 = np.zeros(n)
                for a in range(3):
                    g0[flat := sum(a * 3 ** t for t in range(N))] += 1
                g1[sum(0 * 3 ** t for t in range(N)) + 1] = 1
                z0 = np.concatenate([g0, g1]) + 0.3 * rng.normal(size=2 * n)
            res = minimize(f, z0, jac=True, method='L-BFGS-B', options={'maxiter': 4000, 'gtol': 1e-12, 'ftol': 1e-15})
            if res.fun < best:
                best, bestz = res.fun, res.x
        # padding bound
        u = np.zeros(n); v = np.zeros(n); u[0] = 1; v[3 ** (N - 1)] = 1   # e0 (x) 0^{N-1}, e1 (x) 0^{N-1}
        qpad = qg(u, v)[0] / 2.0
        print(f"N={N}: numerical min q_N(J)/||J||^2 = {best:.6e}  (padding bound 2^(1-N) = {2.0 ** (1 - N):.6e}, "
              f"padded value {qpad:.6e}, ratio min/2^(1-N) = {best / 2.0 ** (1 - N):.4f})", flush=True)
        if N <= 6:
            np.save(f"kappa_min_N{N}.npy", bestz)

if __name__ == "__main__":
    main()
