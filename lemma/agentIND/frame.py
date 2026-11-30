"""Frame compensation (FC): q_N(Pi) = O - D/6 (user's six-frame identity, TWO_THIRDS_AND_FRAME.md item 2).

Exact closed forms used here (U(3) twirl of the residual form A -> q_{N-1}(U(A (x) I)U^*)):
    S = sum_ab q_{N-1}(Pi_ab),  T = Tr_s Pi,
    D = (3/4) (S + q_{N-1}(T)),   O = (9 S - 3 q_{N-1}(T)) / 8,   O - D/6 = S - q_{N-1}(T)/2 = q_N(Pi).
Each is a 'one-site-modified' Werner form <Pi, (alpha id + beta Tr(.)I)_s (x) Phi_{N-1} Pi>:
    q: (1, -1/2),  D: (3/4, 3/4),  O: (9/8, -3/8).
Per direction (real unit e at copy s):  D(e) = 9 q_{N-1}(<e|Pi|e>) = q_{N-1}(X(ee^T)),
    O(e) = 3 q_N(Q_e Pi Q_e) = average of q_{N-1}(X(uv^*)) over orthonormal pairs u, v in e^perp,  E_e D(e) = D, E_e O(e) = O.
modes:
  stats  M s file...      D, O, O/D, slack 6O - D at every copy; frame-resolved KKT identity
                          O(e) - D(e)/6 = q_N - 6 h_e  (h_e = multiplier term, traceless in e)
  advFC  M s nrand        minimise q_N / D over B_M (inf of c - 1/6 in 'O >= c D')
  advSFC M s nrand        minimise O(e)/D(e) at e = |0>, copy s, over B_M
"""
import sys, os, time
import numpy as np
from indlib import *


def form_and_grad(X, N, s, alpha, beta, t=0.5):
    """f = <P, (alpha id + beta Tr I)_s (x) Phi_t' P>, Euclidean gradient 4 * (operator) X  (X orthonormal)."""
    m = X.shape[1]
    f = 0.0
    Y = np.zeros_like(X)
    for K in subsets(N):
        nt = sum(1 for r in range(N) if r not in K and r != s)
        wK = (-t) ** nt * (alpha if s in K else beta)
        if wK == 0:
            continue
        k = len(K)
        if k == 0:
            f += wK * m * m; Y += wK * m * X; continue
        if k == N:
            f += wK * m; Y += wK * X; continue
        Ms = [mat(X[:, a], N, K) for a in range(m)]
        Kc = Ms[0][1]; Ms = [x[0] for x in Ms]
        if k <= N - k:
            rho = sum(Mx @ Mx.T for Mx in Ms)
            f += wK * np.sum(rho * rho)
            for a in range(m):
                Y[:, a] += wK * unmat(rho @ Ms[a], N, K, Kc)
        else:
            G = [[Ms[a].T @ Ms[b] for b in range(m)] for a in range(m)]
            f += wK * sum(np.sum(G[a][b] * G[a][b]) for a in range(m) for b in range(m))
            for c in range(m):
                Y[:, c] += wK * unmat(sum(Ms[a] @ G[a][c] for a in range(m)), N, K, Kc)
    return f, 4 * Y


def DO(X, N, s):
    D, _ = form_and_grad(X, N, s, 0.75, 0.75)
    O, _ = form_and_grad(X, N, s, 9 / 8, -3 / 8)
    return D, O


def dir_terms(X, N, s, e, grad=False):
    """D(e) = 9 q_{N-1}(<e|Pi|e>), O(e) = 3 q_N(Q Pi Q), with gradients if asked."""
    Pe = np.outer(e, e)
    Ma = [mat(X[:, i], N, (s,)) for i in range(2)]
    L = np.stack([e @ Mx[0] for Mx in Ma], 1)
    qd, Yd = q_and_phiL(L, N - 1)
    QX = X - np.stack([apply_site(Pe, X[:, i], N, s) for i in range(2)], 1)
    qc, Yc = q_and_phiL(QX, N)
    if not grad:
        return 9 * qd, 3 * qc
    gD = np.zeros_like(X); gO = np.zeros_like(X)
    for i in range(2):
        Z = np.outer(e, Yd[:, i])
        gD[:, i] = 9 * 4 * unmat(Z, N, (s,), Ma[i][1])
        gO[:, i] = 3 * 4 * (Yc[:, i] - apply_site(Pe, Yc[:, i], N, s))
    return 9 * qd, 3 * qc, gD, gO


if __name__ == '__main__':
    mode = sys.argv[1]
    M, s = int(sys.argv[2]), int(sys.argv[3])
    if mode == 'stats':
        for f in sys.argv[4:]:
            X = np.load(f)
            q = q_and_phiX(X, M)[0]
            print(f"{os.path.basename(f)}: M = {M}, q_M = {q:.8f}")
            for c in range(M):
                D, O = DO(X, M, c)
                print(f"   copy {c}: D = {D:.6f}, O = {O:.6f}, O - D/6 = {O - D/6:.8f}, slack 6O - D = {6*O - D:.6f}, "
                      f"O/D = {O/D:.4f} (FC needs > 1/6 = 0.1667), q/D = {q/D:.4f}")
            # frame-resolved identity at copy s (KKT point): O(e) - D(e)/6 = q - 6 h_e
            qq, gn, gfull, lam, Nm, gt = kkt(X, M)
            rng = np.random.default_rng(2)
            vals = []
            for _ in range(200):
                e = rng.normal(size=3); e /= np.linalg.norm(e)
                De, Oe = dir_terms(X, M, s, e)
                vals.append((De, Oe, Oe - De / 6))
            vals = np.array(vals)
            print(f"   copy {s}, 200 random real e: D(e) in [{vals[:,0].min():.5f}, {vals[:,0].max():.5f}], "
                  f"O(e) in [{vals[:,1].min():.5f}, {vals[:,1].max():.5f}], O(e) - D(e)/6 in [{vals[:,2].min():.6f}, "
                  f"{vals[:,2].max():.6f}] (q = {q:.6f}; spread = 6 x multiplier term), min O(e)/D(e) = {(vals[:,1]/vals[:,0]).min():.4f}")
    elif mode in ('advFC', 'advSFC'):
        nr = int(sys.argv[4])
        rng = np.random.default_rng(int(sys.argv[5]) if len(sys.argv) > 5 else 21)
        e0 = np.array([1.0, 0, 0])

        def fg(X):
            if mode == 'advFC':
                q, gq = form_and_grad(X, M, s, 1.0, -0.5)
                D, gD = form_and_grad(X, M, s, 0.75, 0.75)
                R = q / D
                return R, (gq - R * gD) / D
            De, Oe, gD, gO = dir_terms(X, M, s, e0, grad=True)
            R = Oe / De
            return R, (gO - R * gD) / De
        for i in range(nr):
            t0 = time.time()
            X, f, gn = riemannian_min_general(fg, rng.normal(size=(3 ** M, 2)), M, iters=600)
            q = q_and_phiX(X, M)[0]
            D, O = DO(X, M, s)
            De, Oe = dir_terms(X, M, s, e0)
            print(f"{mode} M={M} start {i}: min ratio = {f:.6f} |grad_tan| {gn:.1e}; there q_M/2 = {q/2:.6f}, D = {D:.5f}, O = {O:.5f}, "
                  f"O/D = {O/D:.4f}, D(e0) = {De:.5f}, O(e0) = {Oe:.5f} ({time.time()-t0:.0f}s)", flush=True)
            np.save(f"{mode}_M{M}_s{s}_{i}.npy", X)
