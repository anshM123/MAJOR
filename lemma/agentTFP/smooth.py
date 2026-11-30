"""Smooth-support compensation along the exact thick path z+eps g, b+eps f (Addendum 12 sec 1, lam=mu=eps).
For D = D_i = Tr_i(R-T) (no traces over >=2 sites) and any W_j, V_j > 0 at the sites j of D:
    || W^{-1/2} D V^{-1/2} ||^2 >= sum_j ||Tr_j D||^2 / Tr(W_j V_j)          [proved]
With W_j = P_j + d(1-P_j), V_j = Q_j + d(1-Q_j) (P_j,Q_j = supports of the ket / bra marginals of D at j, cut 1e-12 relative),
    m_i >= sum_j L_j (1/Tr(W_jV_j) - 1/2) - (||W^{-1/2} D V^{-1/2}||^2 - ||D||^2).
Report best such bound over d, versus exact sum m_i, S_B, and exact Sum m_i + 2 S_B."""
import numpy as np, itertools
CUTS = [1e-12, 1e-8, 1e-6, 1e-4, 1e-3, 1e-2, 3e-2, 1e-1]
from analyse import word, trJ, analyse
n = 4
e = [word([1 if j == i else 0 for j in range(n)]) for i in range(n)]; h = [word([0 if j == i else 1 for j in range(n)]) for i in range(n)]
z0 = (e[0] + e[1]) / np.sqrt(2); a = (e[2] + e[3]) / np.sqrt(2); b0 = (h[2] + h[3]) / np.sqrt(2); v = -(h[0] + h[1]) / np.sqrt(2)
g = word([2, 2, 2, 2]); f = (word([2, 1, 1, 1]) + word([1, 2, 1, 1]) + word([1, 1, 2, 1]) + word([1, 1, 1, 2])) / 2


def site_mult(D, A, j, m, side):
    T = D.reshape((3,) * (2 * m)); ax = j if side == 'ket' else m + j
    A = A if side == 'ket' else A.T
    return np.moveaxis(np.tensordot(A, T, axes=([1], [ax])), 0, ax).reshape(3 ** m, 3 ** m)


def supp(D, j, m, side, cut=1e-12):
    T = D.reshape((3,) * (2 * m)); ax = j if side == 'ket' else m + j
    Y = np.moveaxis(T, ax, 0).reshape(3, -1); w, U = np.linalg.eigh(Y @ Y.conj().T)
    U = U[:, w > cut * w.max()]; P = U @ U.conj().T
    return P if side == 'ket' else P.T


def msq(M):
    w, U = np.linalg.eigh(M); return U @ np.diag(w ** -0.5) @ U.conj().T


print(" eps   | exact sum m_i  2S_B   sum m_i+2S_B | best smooth bound on sum m_i (d*)  | exact-support (tau) bound")
import sys
pts = [(eps, z0 + eps * g, b0 + eps * f, a, v) for eps in [0.2, 0.05, 0.01]]
for fn in sys.argv[1:]:
    Xs, Ys, s = np.load(fn, allow_pickle=True)
    pts.append((fn, s[0] * Xs[:, 0], Ys[:, 0], s[1] * Xs[:, 1], Ys[:, 1]))
for eps, z, b, a, v in pts:
    r = analyse(z, b, a, v, n, verbose=False)
    best = {}; exact_tau = 0.
    for i in range(n):
        D = trJ(z, b, (i,), n) - trJ(a, v, (i,), n); m = n - 1
        T = D.reshape((3,) * (2 * m))
        L = [np.linalg.norm(np.trace(T, axis1=j, axis2=m + j)) ** 2 for j in range(m)]
        PQ = [(supp(D, j, m, 'ket'), supp(D, j, m, 'bra')) for j in range(m)]
        PQc = {c: [(supp(D, j, m, 'ket', c), supp(D, j, m, 'bra', c)) for j in range(m)] for c in CUTS}
        exact_tau += sum(Lj * (1 / max(np.trace(P @ Q).real, 1e-300) - 0.5) for Lj, (P, Q) in zip(L, PQ) if Lj > 1e-20)
        for c, d in itertools.product(CUTS, np.logspace(-8, 0, 41)):
            Dp = D.copy(); tau = []
            for j, (P, Q) in enumerate(PQc[c]):
                Wm = P + d * (np.eye(3) - P); Vm = Q + d * (np.eye(3) - Q)
                Dp = site_mult(site_mult(Dp, msq(Wm), j, m, 'ket'), msq(Vm), j, m, 'bra')
                tau.append(np.trace(Wm @ Vm).real)
            bnd = sum(Lj * (1 / tj - 0.5) for Lj, tj in zip(L, tau)) - (np.linalg.norm(Dp) ** 2 - np.linalg.norm(D) ** 2)
            best[(c, d)] = best.get((c, d), 0.) + bnd
    dstar = max(best, key=best.get)
    print(f" {eps} | {sum(r['m']):+.3e}  {2*r['SB']:.3e}  {sum(r['m'])+2*r['SB']:+.3e} | {best[dstar]:+.3e} (cut,d={dstar[0]:.0e},{dstar[1]:.1e}) | {exact_tau:+.3e}")
