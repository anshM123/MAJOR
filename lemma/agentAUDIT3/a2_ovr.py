"""a2: agentOVR Lemma 1, Theorem 1 (common product anchor), Corollary 2, Prop 5 / 5.3 reductions."""
import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from audlib import *
from scipy.optimize import minimize

rng = np.random.default_rng(11)
T2 = 1 / np.sqrt(2)

# ------------------------------------------------------------------ Lemma 1
print("== Lemma 1: P>=0, P|00>=0  =>  g(P) = -2|P_{01,10}| ==")
w1 = 0; wid = 0
for trial in range(3000):
    r = 1 + trial % 3
    X = rng.normal(size=(4, r)) + 1j * rng.normal(size=(4, r))
    X[0, :] = 0
    if trial % 7 == 0:
        X[3, :] = 0  # no 11 row
    if trial % 11 == 0:
        X[1, :] = 0  # 01 row zero -> c = 0
    P = X @ X.conj().T
    c = P[1, 2]
    w1 = max(w1, abs(g_w(P) + 2 * abs(c)))
    # identity <m|P^G|m> = <w|P|w> + 2 Re(c e^{2i th} conj det M)
    M = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
    m = M.reshape(4)
    th = np.angle(m[3])
    w = np.array([0, m[1], np.conj(m[2]) * np.exp(2j * th), m[3]])
    lhs = np.vdot(m, PGamma(P) @ m).real
    rhs = np.vdot(w, P @ w).real + 2 * (c * np.exp(2j * th) * np.conj(np.linalg.det(M))).real
    wid = max(wid, abs(lhs - rhs))
print(f"  max |g + 2|c||  over 3000 P (rank 1-3, edge rows zeroed): {w1:.2e};  identity err {wid:.2e}")
# direct-inf cross-check on a few (independent of Wootters)
dd = max(abs(g_direct(P, rng, 10) + 2 * abs(P[1, 2])) for P in
         [(lambda X: X @ X.conj().T)(np.vstack([np.zeros((1, 3)), rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))])) for _ in range(6)])
print(f"  direct-inf cross-check (6 P): max |g_direct + 2|c|| = {dd:.2e}")


# ------------------------------------------------------------------ Theorem 1
def local_bases(z_list, d):
    Bs = []
    for z in z_list:
        M = np.column_stack([z] + [rng.normal(size=d) + 1j * rng.normal(size=d) for _ in range(d - 1)])
        Q, _ = np.linalg.qr(M)
        Q[:, 0] = z  # QR may rephase; restore exactly
        Q[:, 1:] -= np.outer(z, z.conj() @ Q[:, 1:])
        Q2, _ = np.linalg.qr(Q)
        Q2 *= (z.conj() @ Q2[:, 0]) / abs(z.conj() @ Q2[:, 0])  # first column = z
        Bs.append(Q2)
    return Bs


def anchored_frame(d, n, rng, sparse=None):
    zs = [rnd_vec(d, 1, rng) for _ in range(n)]
    Bs = local_bases(zs, d)
    BB = Bs[0]
    for B in Bs[1:]:
        BB = np.kron(BB, B)
    z = BB[:, 0].copy()
    cu = rng.normal(size=d ** n) + 1j * rng.normal(size=d ** n)
    cv = rng.normal(size=d ** n) + 1j * rng.normal(size=d ** n)
    if sparse is not None:
        cu *= (rng.random(d ** n) < sparse); cv *= (rng.random(d ** n) < sparse)
        cu[1 + rng.integers(d ** n - 1)] += 1; cv[1 + rng.integers(d ** n - 1)] += 1
    cu[0] = 0; cv[0] = 0
    cu /= np.linalg.norm(cu); cv /= np.linalg.norm(cv)
    return (z, BB @ cu), (z, BB @ cv), cu, cv


def supp_sizes(d, n):
    idx = np.array(list(np.ndindex(*(d,) * n)))
    return (idx != 0).sum(1), [sum(1 << j for j in range(n) if x[j] != 0) for x in idx]


print("== Theorem 1: closed forms and CGSL_tw / AH_tw on anchored frames ==")
werr = 0; wmin_c = np.inf; wmin_a = np.inf; wA5 = np.inf
for trial in range(90):
    d, n = [(2, 2), (2, 3), (2, 4), (3, 2), (3, 3), (2, 5)][trial % 6]
    t = [0.2, 0.5, 2 / 3, T2, 0.9, 1.0][trial % 6]
    U, V, cu, cv = anchored_frame(d, n, rng, sparse=(0.3 if trial % 2 else None))
    Q = tw_quantities(U, V, d, n, t)
    sz, smask = supp_sizes(d, n)
    for S in range(1, 2 ** n):
        cf = -2 * abs(sum(np.conj(cv[i]) * cu[i] for i in range(d ** n) if smask[i] == S))
        werr = max(werr, abs(g_w(Q["P"][S]) - cf))
    cfA = -2 * abs(np.sum(np.conj(cv) * cu * (-t) ** sz))
    werr = max(werr, abs(Q["gA"] - cfA))
    A5 = Q["B"] - np.sum(np.abs(cu * cv) * t ** (sz - 1.0))
    wA5 = min(wA5, A5)
    wmin_c = min(wmin_c, Q["cgsl_slack"]); wmin_a = min(wmin_a, Q["ah_slack"])
print(f"  closed-form errors (sector g, AH g): {werr:.2e};  min B_t - sum|c d| t^(|x|-1): {wA5:+.3e}")
print(f"  min CGSL_tw slack {wmin_c:+.3e}, min AH_tw slack {wmin_a:+.3e} over 90 anchored frames, t in [0.2,1]")

print("== equality manifold (d=2 single excitation u1=sum a_j|1_j>, v1=sum b_j|1_j>) ==")
for n in [2, 3, 4, 5]:
    for t in [0.5, 2 / 3, 0.9]:
        a = rng.normal(size=n) + 1j * rng.normal(size=n); b = rng.normal(size=n) + 1j * rng.normal(size=n)
        z = basis(2, n, [0] * n)
        u1 = sum(a[j] * basis(2, n, [1 if k == j else 0 for k in range(n)]) for j in range(n)); u1 /= np.linalg.norm(u1)
        v1 = sum(b[j] * basis(2, n, [1 if k == j else 0 for k in range(n)]) for j in range(n)); v1 /= np.linalg.norm(v1)
        Q = tw_quantities((z, u1), (z, v1), 2, n, t)
        pred = 2 * t * (np.sum(np.abs(a * b)) / np.linalg.norm(a) / np.linalg.norm(b) - abs(np.vdot(v1, u1)))
        print(f"  n={n} t={t:.3f}: CGSL slack F+2B = {Q['cgsl_slack']:+.2e};  g(A)+2tB = {Q['gA'] + 2 * t * Q['B']:.6f} vs 2t(sum|c||d|-|<v1|u1>|) = {pred:.6f}")

print("== adversarial: minimise CGSL_tw and AH_tw slack over anchored frames ==")


def adv_anch(d, n, t, starts, seed, which="cgsl_slack"):
    r = np.random.default_rng(seed)
    N = d ** n

    def unpack(x):
        zs = []
        i = 0
        for j in range(n):
            v = x[i:i + d] + 1j * x[i + d:i + 2 * d]; i += 2 * d
            zs.append(v / np.linalg.norm(v))
        z = kron_all(zs)
        a = x[i:i + N] + 1j * x[i + N:i + 2 * N]; i += 2 * N
        b = x[i:i + N] + 1j * x[i + N:i + 2 * N]
        a = a - z * np.vdot(z, a); b = b - z * np.vdot(z, b)
        return (z, a / np.linalg.norm(a)), (z, b / np.linalg.norm(b))

    def f(x):
        U, V = unpack(x)
        return tw_quantities(U, V, d, n, t)[which]
    best = np.inf
    for s in range(starts):
        res = minimize(f, r.normal(size=2 * n * d + 4 * N), method="L-BFGS-B", options=dict(maxiter=300))
        best = min(best, res.fun)
    return best


for (d, n) in [(2, 2), (2, 3), (3, 2), (2, 4)]:
    for t in [2 / 3, 1.0]:
        print(f"  d={d} n={n} t={t:.3f}: min CGSL_tw slack {adv_anch(d, n, t, 4, n * 7 + d):+.3e}; min AH_tw slack {adv_anch(d, n, t, 3, n * 5 + d, 'ah_slack'):+.3e}")

# ------------------------------------------------------------------ Corollary 2
print("== Corollary 2: anchored core x arbitrary spectator pair (t<=1/sqrt2) ==")
mc = np.inf; ma = np.inf
for trial in range(24):
    d, nc, m = [(2, 2, 2), (2, 3, 1), (3, 2, 1), (2, 2, 3)][trial % 4]
    t = [2 / 3, T2][trial % 2]
    Uc, Vc, _, _ = anchored_frame(d, nc, rng)
    phi, chi = rnd_vec(d, m, rng), rnd_vec(d, m, rng)
    if trial % 3 == 0 and d == 2:
        phi, chi = basis(2, m, [0] * m), W_state(m)
    U = (np.kron(Uc[0], phi), np.kron(Uc[1], phi)); V = (np.kron(Vc[0], chi), np.kron(Vc[1], chi))
    Q = tw_quantities(U, V, d, nc + m, t)
    mc = min(mc, Q["cgsl_slack"]); ma = min(ma, Q["ah_slack"])
print(f"  min CGSL_tw slack {mc:+.3e}, min AH_tw slack {ma:+.3e}")

# ------------------------------------------------------------------ Prop 5 / 5.3
print("== Prop 5: orthogonal-site frames, AH_tw excess == (O1 gap)/t;  Prop 5.3: O1 gap <= t * S1 gap ==")


def G_apply(X, n, t, off=0):
    for j in range(n):
        X = X + t * (X - swapF(X, j, n, off))  # (1 + 2t P^a_j) = 1 + t(1 - F_j)
    return X


w5 = 0; w53 = -np.inf
for trial in range(60):
    d, m = [(2, 1), (2, 2), (2, 3), (3, 1), (3, 2)][trial % 5]
    t = [0.5, 2 / 3, T2][trial % 3]
    half = trial % 2 == 0
    ph0 = rnd_vec(d, m, rng); ph1 = ph0 if half else rnd_vec(d, m, rng)
    ch0, ch1 = rnd_vec(d, m, rng), rnd_vec(d, m, rng)
    k0, k1 = basis(d, 1, [0]), basis(d, 1, [1])
    U = (np.kron(k0, ph0), np.kron(k1, ph1)); V = (np.kron(k0, ch0), np.kron(k1, ch1))
    n = m + 1
    Q = tw_quantities(U, V, d, n, t)
    exc = -Q["gA"] / (2 * t) - Q["B"]
    def en(a, b):
        X = two_copy(a, b, d, m); return np.vdot(X, G_apply(X, m, t)).real - 1
    pGq = np.vdot(two_copy(ph0, ch1, d, m), G_apply(two_copy(ph1, ch0, d, m), m, t))
    o1 = t * abs(pGq) - t * Q["B"] - np.sqrt(max(en(ph0, ch0), 0) * max(en(ph1, ch1), 0))
    # AH excess as defined: excess = -g/(2t) - B ; claim: g = min(2 sqrt(e00 e11) - 2t|<p|G|q>|, >=0 branch)
    A = Q["A"]
    gpred = min(2 * np.sqrt(max(en(ph0, ch0), 0) * max(en(ph1, ch1), 0)) - 2 * t * abs(pGq), 2 * np.sqrt(A[1, 1].real * A[2, 2].real))
    w5 = max(w5, abs(Q["gA"] - gpred), abs(A[0, 3]), abs(A[0, 1]) + abs(A[0, 2]) + abs(A[1, 3]) + abs(A[2, 3]))
    if half:
        # S1 gap: |o| - B_nu - kappa sqrt(e0 e1)
        s = law(ph0, ph0, d, m); nu = law(ch0, ch1, d, m)
        ks = np.array([popcount(T) for T in range(2 ** m)])
        Bnu = sum(t ** ks[E] * np.sqrt(max(s[E], 0) * max(nu[E], 0)) for E in range(2 ** m) if ks[E] % 2 == 0)
        s1 = abs(np.vdot(ch0, ch1)) - Bnu - (1 - t) / t * np.sqrt(en(ph0, ch0) * en(ph0, ch1))
        w53 = max(w53, o1 - t * s1)
        assert abs(Bnu - Q["B"]) < 1e-10, (Bnu, Q["B"])
print(f"  X-state: max |g(A) - min(2sqrt(e00e11)-2t|pGq|, 2sqrt(A11A22))| + off-X entries = {w5:.2e};  max (O1gap - t*S1gap) = {w53:+.3e} (<=0 needed); B_t == B_nu checked")
