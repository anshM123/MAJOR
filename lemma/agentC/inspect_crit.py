"""Find critical zeros (t free) and print structural data: sector weights w_K,
normality, trace, singular values, marginal spectra.
usage: python3 inspect_crit.py n runs seed t0
"""
import sys, itertools
import numpy as np
from scipy.optimize import least_squares
from clib import Phi, thickness, ptrace_keep

n = int(sys.argv[1]); runs = int(sys.argv[2]); seed = int(sys.argv[3]); t0 = float(sys.argv[4])
N = 3 ** n
rng = np.random.default_rng(seed)


def unpack(x):
    A = (x[:2 * N] + 1j * x[2 * N:4 * N]).reshape(N, 2)
    B = (x[4 * N:6 * N] + 1j * x[6 * N:8 * N]).reshape(N, 2)
    return A, B, x[-1]


def resid(x):
    A, B, t = unpack(x)
    U, _ = np.linalg.qr(A); V, _ = np.linalg.qr(B)
    C = A @ B.conj().T
    C = C / np.linalg.norm(C)
    D = Phi(C, n, t)
    r = np.concatenate([(U.conj().T @ D).ravel(), (D @ V).ravel()])
    return np.concatenate([r.real, r.imag])


def sector_weights(C):
    # w_K = || Pi_K C ||^2, Pi_K = E on K, P0 elsewhere; computed via Mobius from ||Tr_S C||^2
    out = {}
    tr = {}
    for r in range(n + 1):
        for S in itertools.combinations(range(n), r):
            keep = [i for i in range(n) if i not in S]
            T = ptrace_keep(C, n, keep) if keep else np.array([[np.trace(C)]])
            tr[S] = np.linalg.norm(T) ** 2 / 3 ** len(S)  # = ||E_S (x) id C||^2
    for r in range(n + 1):
        for K in itertools.combinations(range(n), r):
            # Pi_K = prod_{i in K} E_i prod_{i not in K} (1-E_i)
            s = 0
            rest = [i for i in range(n) if i not in K]
            for r2 in range(len(rest) + 1):
                for T in itertools.combinations(rest, r2):
                    s += (-1) ** r2 * tr[tuple(sorted(K + T))]
            out[K] = s
    return out


for k in range(runs):
    x0 = rng.standard_normal(8 * N + 1); x0[-1] = t0
    sol = least_squares(resid, x0, xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=4000)
    A, B, t = unpack(sol.x)
    C = A @ B.conj().T; C /= np.linalg.norm(C)
    th, eu, ev = thickness(C, n)
    lam = 1 - 3 * t
    w = sector_weights(C)
    Wk = [sum(v for K, v in w.items() if len(K) == j) for j in range(n + 1)]
    normal = np.linalg.norm(C @ C.conj().T - C.conj().T @ C)
    herm = min(np.linalg.norm(C - C.conj().T), np.linalg.norm(C + C.conj().T))
    print(f"run {k} |r|={np.linalg.norm(sol.fun):.1e} t={t:.8f} lam={lam:.6f} thick={th:.4f} |trC|={abs(np.trace(C)):.4f} normal={normal:.2e} herm={herm:.2e}")
    print("   W_k =", np.round(Wk, 6), " sum lam^k W_k =", sum(lam ** j * Wk[j] for j in range(n + 1)))
    print("   range marg:", [np.round(e, 4) for e in eu], " corange marg:", [np.round(e, 4) for e in ev])
    np.save(f"sol_n{n}_s{seed}_{k}.npy", np.array([t] + list(C.ravel())))
