"""Minimise q_{n,2/5}(Pi)/2 over real (approximately) strongly balanced rank-2 projectors Pi = V V^T (penalty)."""
import numpy as np, sys
from scipy.optimize import minimize
from dimlib import apply_M, S


def pen_and_grad(V, n):
    D = V.shape[0]
    G = V.T @ V
    f = np.sum((G - np.eye(2)) ** 2)
    g = 4 * V @ (G - np.eye(2))
    for i in range(n):
        T = [np.moveaxis(V[:, a].reshape([3] * n), i, 0).reshape(3, -1) for a in range(2)]
        gT = [np.zeros_like(T[0]) for _ in range(2)]
        for a in range(2):
            for b in range(2):
                R = T[a] @ T[b].T - (np.eye(3) / 3 if a == b else 0)
                f += np.sum(R ** 2)
                gT[a] += 4 * R @ T[b] / 2  # each (a,b) and (b,a) contribute; split
                gT[b] += 4 * R.T @ T[a] / 2
        for a in range(2):
            g[:, a] += np.moveaxis(gT[a].reshape([3] * n), 0, i).reshape(D)
    return f, g


def balance_defect(V, n):
    Q, _ = np.linalg.qr(V)
    f, _ = pen_and_grad(Q, n)
    return f


def run(n, seed, lam=200.0, s=S, x0=None):
    D = 3 ** n
    rng = np.random.default_rng(seed)

    def obj(x):
        V = x.reshape(D, 2)
        P = V @ V.T
        MP = apply_M(P, n, s)
        fq = np.sum(P * MP) / 2
        gq = 2 * MP @ V
        fp, gp = pen_and_grad(V, n)
        return fq + lam * fp, (gq + lam * gp).ravel()

    if x0 is None:
        x0 = np.linalg.qr(rng.standard_normal((D, 2)))[0].ravel()
    res = minimize(obj, x0, jac=True, method="L-BFGS-B", options={"maxiter": 20000, "gtol": 1e-12})
    V = np.linalg.qr(res.x.reshape(D, 2))[0]
    P = V @ V.T
    return V, np.sum(P * apply_M(P, n, s)) / 2, balance_defect(V, n)


if __name__ == "__main__":
    n = int(sys.argv[1]); ns = int(sys.argv[2])
    for sd in range(ns):
        V, r, bd = run(n, sd)
        print(n, sd, "ratio", r, "baldefect", bd, flush=True)
        np.save(f"bal_n{n}_s{sd}.npy", V)
