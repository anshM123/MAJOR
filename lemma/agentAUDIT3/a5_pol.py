"""a5: agentPOL Theorem 1 (g_j(U,U) = 2F(rho,rho~) - 4Tr rho rho~; Klein LP; density) and Theorem 2 (MID, split identity).
3-qubit frames, psi = (u0|0>_L + u1|1>_L)/sqrt2, rho = rho_{jL}.  g_j(U,V) compared against Wootters g(P_{j}(U,V))."""
import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from audlib import *
from scipy.optimize import minimize

rng = np.random.default_rng(41)
I2 = np.eye(2)


def rho_jL(U, j):
    psi = (np.kron(U[0], [1, 0]) + np.kron(U[1], [0, 1])) / np.sqrt(2)
    return reduced(psi, 2, 4, [j, 3])


def wootters_lams(r):
    rt = YY @ r.conj() @ YY
    s = psd_sqrt(r)
    return np.sqrt(np.clip(np.linalg.eigvalsh(s @ rt @ s), 0, None))


def closed_form(r):
    lam = wootters_lams(r)
    return 2 * lam.sum() ** 2 - 4 * np.sum(lam ** 2)


def gsec(U, V, j):
    return g_w(P_S_direct(U, V, 2, 3, 1 << j))


def RA(r, A):
    K = np.kron(I2, A)
    return K @ r @ K.conj().T


def val(r, sg, A):
    return 2 * np.trace(RA(r, A)).real - 4 * np.trace(RA(r, A) @ sg).real


def sl2_inf(r, sg, starts=20, seed=0):
    rr = np.random.default_rng(seed)

    def f(x):
        N = (x[:4] + 1j * x[4:]).reshape(2, 2)
        dt = np.linalg.det(N)
        if abs(dt) < 1e-10:
            return 1e6
        return val(r, sg, N / np.sqrt(dt))
    best = np.inf
    for s in range(starts):
        x0 = rr.normal(size=8) if s else np.array([1, 0, 0, 1, 0, 0, 0, 0.])
        res = minimize(f, x0, method="BFGS")
        best = min(best, res.fun)
    return best


def frame_from(v0, v1):
    Q, _ = np.linalg.qr(np.column_stack([v0, v1]))
    return (Q[:, 0], Q[:, 1])


def lowrank_frame(rng, R):
    """u_k = sum_r x_{k,r}(site j=0) (x) y_r(sites 1,2) with R < 4 terms -> rho_{0L} rank <= R"""
    ys = [rnd_vec(2, 2, rng) for _ in range(R)]
    vs = []
    for k in range(2):
        vs.append(sum(np.kron(rnd_vec(2, 1, rng), y) for y in ys))
    return frame_from(*vs)


z3 = basis(2, 3, [0, 0, 0]); o3 = basis(2, 3, [1, 1, 1])
named = {
    'GHZ': (z3, o3),
    'onesite': (basis(2, 3, [0, 0, 0]), basis(2, 3, [1, 0, 0])),
    'Wcore': (z3, W_state(3)),
    'D1D2': (dicke(3, 1), dicke(3, 2)),
    'prod-prod': (basis(2, 3, [0, 0, 0]), basis(2, 3, [0, 1, 1])),
    'Bell-x': (np.kron([1, 0], (basis(2, 2, [0, 0]) + basis(2, 2, [1, 1])) / np.sqrt(2)), np.kron([1, 0], (basis(2, 2, [0, 1]) + basis(2, 2, [1, 0])) / np.sqrt(2))),
    '0^3,GHZ-': (z3, None),
}
named['0^3,GHZ-'] = frame_from(z3, (z3 - o3) / np.sqrt(2) + 0.3 * basis(2, 3, [0, 1, 0]))

print("== Theorem 1(b): g(P_j(U,U)) [Wootters] vs 2F - 4 Tr rho rho~  (all sites j) ==")
w_named = 0
for nm, U in named.items():
    errs = [gsec(U, U, j) - closed_form(rho_jL(U, j)) for j in range(3)]
    ranks = [np.linalg.matrix_rank(rho_jL(U, j), tol=1e-10) for j in range(3)]
    w_named = max(w_named, max(abs(e) for e in errs))
    print(f"  {nm:9s}: ranks {ranks}  errors {[f'{e:+.1e}' for e in errs]}")
w_rand = 0; w_low = 0
for trial in range(200):
    U = rnd_frame(2, 3, rng)
    w_rand = max(w_rand, max(abs(gsec(U, U, j) - closed_form(rho_jL(U, j))) for j in range(3)))
for trial in range(120):
    U = lowrank_frame(rng, 1 + trial % 3)
    w_low = max(w_low, max(abs(gsec(U, U, j) - closed_form(rho_jL(U, j))) for j in range(3)))
print(f"  max error: named {w_named:.1e}, 200 random {w_rand:.1e}, 120 rank-deficient(rho_0L rank 1..3) {w_low:.1e}")

print("== Lemma 0: g(P_j(U,V)) [Wootters] vs inf_{A in SL2} [2Tr rho^A - 4Tr(rho^A sigma)] (direct optimisation) ==")
w0 = 0; w0s = 0
cases = [(rnd_frame(2, 3, rng), rnd_frame(2, 3, rng)) for _ in range(8)] + [(named['GHZ'], named['Wcore']), (named['onesite'], named['onesite']), (named['GHZ'], named['GHZ']), (lowrank_frame(rng, 1), lowrank_frame(rng, 2))]
for (U, V) in cases:
    for j in range(3):
        g = gsec(U, V, j)
        a = sl2_inf(rho_jL(U, j), rho_jL(V, j), starts=10, seed=j)
        b = sl2_inf(rho_jL(V, j), rho_jL(U, j), starts=10, seed=j + 5)
        w0 = max(w0, abs(g - a)); w0s = max(w0s, abs(g - b))
print(f"  max |g - inf(rho_U, sigma_V)| = {w0:.1e};  max |g - inf(rho_V, sigma_U)| = {w0s:.1e}  (optimiser tol ~1e-6)")

print("== Theorem 1(a): h(rho) = 1/2 (sum lam)^2 - sum lam^2 for full-rank GENERAL rho (marginal not I/2); >= for singular ==")
wa = 0; wsing = np.inf
for trial in range(25):
    X = rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4)); r = X @ X.conj().T; r /= np.trace(r).real
    R = np.kron(I2, np.trace(r.reshape(2, 2, 2, 2), axis1=0, axis2=2)) - r  # I (x) Tr_j r - r
    def hval(A, r=r, R=R):
        return np.trace(RA(r, A) @ R).real
    best = np.inf
    for s in range(10):
        res = minimize(lambda x: (lambda N: hval(N / np.sqrt(np.linalg.det(N))) if abs(np.linalg.det(N)) > 1e-10 else 1e6)((x[:4] + 1j * x[4:]).reshape(2, 2)), rng.normal(size=8), method="BFGS")
        best = min(best, res.fun)
    lam = wootters_lams(r)
    wa = max(wa, abs(best - (0.5 * lam.sum() ** 2 - np.sum(lam ** 2))))
for trial in range(25):
    k = 1 + trial % 3
    X = rng.normal(size=(4, k)) + 1j * rng.normal(size=(4, k)); r = X @ X.conj().T; r /= np.trace(r).real
    R = np.kron(I2, np.trace(r.reshape(2, 2, 2, 2), axis1=0, axis2=2)) - r
    best = np.inf
    for s in range(10):
        res = minimize(lambda x: (lambda N: np.trace(RA(r, N / np.sqrt(np.linalg.det(N))) @ R).real if abs(np.linalg.det(N)) > 1e-10 else 1e6)((x[:4] + 1j * x[4:]).reshape(2, 2)), rng.normal(size=8), method="BFGS")
        best = min(best, res.fun)
    lam = wootters_lams(r)
    wsing = min(wsing, best - (0.5 * lam.sum() ** 2 - np.sum(lam ** 2)))
print(f"  full rank: max |h_num - formula| = {wa:.1e};  singular (rank 1-3): min (h_num - formula) = {wsing:+.1e}")

print("== Klein-group LP (Steps 3-4): Bell-diagonal rho', random A in SL2 ==")
bell = [np.array([1, 0, 0, 1]) / np.sqrt(2), np.array([0, 1, 1, 0]) / np.sqrt(2), np.array([0, -1j, 1j, 0]) / np.sqrt(2), np.array([1, 0, 0, -1]) / np.sqrt(2)]
paulis = [I2, np.array([[0, 1], [1, 0]]), SY, np.diag([1, -1])]
klein = lambda k, i: k ^ i  # index convention: 0=I,1=x,2=y,3=z ; sigma_x sigma_y ~ sigma_z : 1^2=3 ok
wid = 0; wlp = np.inf
for trial in range(300):
    mu = rng.random(4) * (rng.random(4) < 0.8)
    if mu.sum() == 0:
        mu[0] = 1
    # check Bell vectors = (I (x) sigma_i) Phi+
    rp = sum(mu[i] * np.outer(bell[i], bell[i].conj()) for i in range(4))
    a = rng.normal(size=4) + 1j * rng.normal(size=4)
    A = sum(a[m] * paulis[m] for m in range(4)); A = A / np.sqrt(np.linalg.det(A))
    am = np.array([np.trace(paulis[m] @ A) / 2 for m in range(4)])
    x = np.abs(am) ** 2
    sM = mu.sum()
    Qm = np.array([sum(mu[i] * mu[klein(i, m)] for i in range(4)) for m in range(4)])
    w = 0.5 * Qm.sum() - Qm
    lhs = np.trace(RA(rp, A) @ (sM / 2 * np.eye(4) - rp)).real
    wid = max(wid, abs(lhs - x @ w), abs(Qm.sum() - sM ** 2))
    wlp = min(wlp, lhs - (0.5 * sM ** 2 - np.sum(mu ** 2)))
# verify Bell basis is (I (x) sigma_i)Phi+ up to phase
phip = bell[0]
okb = max(1 - abs(np.vdot(bell[i], np.kron(I2, paulis[i]) @ phip)) for i in range(4))
print(f"  identity Tr[rho'^A R] = sum x_m w_m err {wid:.1e};  min (value - w_0) over 300 (mu, A) = {wlp:+.2e} (>=0);  Bell basis check {okb:.1e}")

print("== Theorem 2: split identity (S) and MID beta_j = g_j(U,V) - (g_j(U,U)+g_j(V,V))/2 >= 0 ==")
wS = 0
for trial in range(200):
    U, V = rnd_frame(2, 3, rng), rnd_frame(2, 3, rng)
    j = trial % 3
    r, sg = rho_jL(U, j), rho_jL(V, j)
    N = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2)); C = N / np.sqrt(np.linalg.det(N))
    if trial % 5 == 0:
        C = C @ np.diag([30, 1 / 30])
    Wu, sv, Vh = np.linalg.svd(C)
    W = Wu @ Vh; Qp = Vh.conj().T @ np.diag(sv) @ Vh  # C = W Q
    W = W / np.sqrt(np.linalg.det(W)); Qp = Qp  # det W=1 since det Q>0, det C=1
    Qh = Vh.conj().T @ np.diag(np.sqrt(sv)) @ Vh
    sgp = RA(sg, W.conj().T)
    D = np.kron(I2, Qh) @ (r - sgp) @ np.kron(I2, Qh)
    rhs = 0.5 * val(r, r, Qp) + 0.5 * val(sgp, sgp, Qp) + 2 * np.sum(np.abs(D) ** 2)
    wS = max(wS, abs(val(r, sg, C) - rhs) / (1 + abs(rhs)))
mb = np.inf
for trial in range(300):
    U, V = rnd_frame(2, 3, rng), rnd_frame(2, 3, rng)
    if trial % 4 == 0:
        V = lowrank_frame(rng, 1 + trial % 3)
    if trial % 7 == 0:
        V = named[list(named)[trial % len(named)]]
    for j in range(3):
        mb = min(mb, gsec(U, V, j) - 0.5 * (gsec(U, U, j) + gsec(V, V, j)))
print(f"  (S) relative err {wS:.1e};  min beta_j over 300 random/structured pairs = {mb:+.3e}")


def adv_mid(starts, seed):
    r = np.random.default_rng(seed)

    def f(x):
        U = frame_from(x[0:8] + 1j * x[8:16], x[16:24] + 1j * x[24:32])
        V = frame_from(x[32:40] + 1j * x[40:48], x[48:56] + 1j * x[56:64])
        return gsec(U, V, 0) - 0.5 * (gsec(U, U, 0) + gsec(V, V, 0))
    best = np.inf
    for s in range(starts):
        res = minimize(f, r.normal(size=64), method="L-BFGS-B", options=dict(maxiter=300))
        best = min(best, res.fun)
    return best


print(f"  adversarial min beta_0 (8 starts) = {adv_mid(8, 5):+.3e}")
