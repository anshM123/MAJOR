"""a0: foundations.  (i) Wootters g == inf_{det M=1}<M|P^Gamma|M> (independent optimisation), incl. singular P;
(ii) P_S direct (1-F_j products) == 2^|S| sum_{T>=S} Q_T; (iii) OVR Prop 0 (a)-(f); (iv) g LU-invariance, superadditivity."""
import numpy as np
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from audlib import *

rng = np.random.default_rng(1)
print("== (i) g_w vs direct inf ==")
worst = 0
for trial in range(25):
    r = [4, 3, 2, 1][trial % 4]
    X = rng.normal(size=(4, r)) + 1j * rng.normal(size=(4, r))
    P = X @ X.conj().T
    a, b = g_w(P), g_direct(P, rng, starts=12)
    worst = max(worst, abs(a - b))
print("max |g_w - g_direct| over 25 random PSD (rank 1..4):", worst)
# special
for name, P in [("I4", np.eye(4)), ("|00><00|", np.diag([1, 0, 0, 0.])), ("2 singlet", None)]:
    if P is None:
        e = np.array([0, 1, -1, 0]) / np.sqrt(2); P = 2 * np.outer(e, e)
    print(name, g_w(P), g_direct(P.astype(complex), rng, 12))

print("== (ii)/(iii) P_S two ways, Prop 0 ==")
for (d, n) in [(2, 3), (3, 2), (2, 4)]:
    U = rnd_frame(d, n, rng); V = rnd_frame(d, n, rng); t = 2 / 3
    P, Q = all_P_S(U, V, d, n)
    e1 = max(np.abs(P[S] - P_S_direct(U, V, d, n, S)).max() for S in range(2 ** n))
    a = np.abs(Q.sum(0) - np.eye(4)).max()
    psd = min(np.linalg.eigvalsh(Q[T]).min() for T in range(2 ** n))
    O = np.array([[np.vdot(U[k], V[l]) for l in range(2)] for k in range(2)])
    SW = np.zeros((4, 4));
    for k in range(2):
        for l in range(2):
            SW[2 * l + k, 2 * k + l] = 1
    alt = sum((-1) ** popcount(T) * Q[T] for T in range(2 ** n))
    # direct <u_k v_l|F|u_k' v_l'> = <u_k|v_l'><v_l|u_k'>
    Fdir = np.array([[np.vdot(U[k], V[l2]) * np.vdot(V[l], U[k2]) for k2 in range(2) for l2 in range(2)] for k in range(2) for l in range(2)])
    b = np.abs(alt - Fdir).max(); b2 = np.abs(alt - np.kron(O, O.conj().T) @ SW).max()
    c = max(np.abs(sum(Q[T] for T in range(2 ** n) if T >> j & 1) - 0.5 * P[1 << j]).max() for j in range(n))
    lam = 1 + 2 * t
    A = sum(t ** popcount(S) * P[S] for S in range(1, 2 ** n))
    A2 = sum((lam ** popcount(T) - 1) * Q[T] for T in range(2 ** n))
    dd = np.abs(A - A2).max()
    print(f"d={d} n={n}: P_S two ways {e1:.1e}; sumQ=I {a:.1e}; minEig Q_T {psd:.1e}; altsum=Fdir {b:.1e}; =(O(x)O^dag)SWAP {b2:.1e}; (c) {c:.1e}; (d) {dd:.1e}")
    sU = sigma_law(U, d, n)
    print("   sigma^U: sum over odd K =", sum(sU[K] for K in range(2 ** n) if popcount(K) % 2), " even-K mass", sum(sU[K] for K in range(2 ** n) if popcount(K) % 2 == 0))

print("== (iv) LU invariance & superadditivity of g ==")
mx = 0; sup = np.inf
for _ in range(200):
    X = rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4)); P = X @ X.conj().T
    Y = rng.normal(size=(4, 2)) + 1j * rng.normal(size=(4, 2)); R = Y @ Y.conj().T
    W1, _ = np.linalg.qr(rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2)))
    W2, _ = np.linalg.qr(rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2)))
    K = np.kron(W1, W2)
    mx = max(mx, abs(g_w(K.conj().T @ P @ K) - g_w(P)))
    sup = min(sup, g_w(P + R) - g_w(P) - g_w(R))
print("LU invariance err", mx, " min [g(P+R)-g(P)-g(R)] =", sup, "(should be >= 0)")
