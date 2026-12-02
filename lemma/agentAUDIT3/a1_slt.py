"""a1: agentSLT Theorem 1 (SL_t, all m), Lemma R, and agentTWB Theorems A, B, C + SLT Corollary 2 end-to-end."""
import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from audlib import *
from scipy.optimize import linprog, minimize

rng = np.random.default_rng(7)
T2 = 1 / np.sqrt(2)


def sl_gaps(phi, chi, d, m, t):
    D = spectator(phi, chi, d, m, t)
    kap = (1 - t) / t
    L = kap * D["e"]
    st = 1 - np.sqrt(D["s"][0] * D["s2"][0])
    return (1 - D["Bspec"]) - L, st - L, D


# ---------------------------------------------------------------- 1. identities + steps
print("== 1. pattern identity e = E lam^X - 1 (direct L_Q), steps S2..S8 ==")
worst = dict(id=0, S2=-np.inf, S3=-np.inf, S4=-np.inf, S5=0, S6=0, S8=-np.inf)
for trial in range(300):
    d, m = [(2, 1), (2, 2), (2, 3), (2, 4), (3, 2), (3, 3)][trial % 6]
    t = rng.uniform(0.05, T2)
    kind = trial % 3
    phi = rnd_vec(d, m, rng)
    chi = rnd_vec(d, m, rng) if kind else kron_all([rnd_vec(d, 1, rng) for _ in range(m)])
    D = spectator(phi, chi, d, m, t)
    worst["id"] = max(worst["id"], abs(D["e"] - e_direct(phi, chi, d, m, t)))
    q, s, s2, ks = D["q"], D["s"], D["s2"], D["ks"]
    worst["S2"] = max(worst["S2"], q[0] - np.sqrt(s[0] * s2[0]))
    P = [np.trace(reduced(phi, d, m, [j]) @ reduced(phi, d, m, [j])).real for j in range(m)]
    P2 = [np.trace(reduced(chi, d, m, [j]) @ reduced(chi, d, m, [j])).real for j in range(m)]
    c = [1 - np.trace(reduced(phi, d, m, [j]) @ reduced(chi, d, m, [j])).real for j in range(m)]
    a, b = 0.25 * sum(1 - x for x in P), 0.25 * sum(1 - x for x in P2)
    worst["S3"] = max(worst["S3"], (1 - a) - s[0], (1 - b) - s2[0])
    worst["S4"] = max(worst["S4"], max(0.5 * ((1 - P[j]) + (1 - P2[j])) - c[j] for j in range(m)))
    mu = float(np.sum(ks * q))
    worst["S5"] = max(worst["S5"], abs(mu - 0.5 * sum(c)))
    podd = float(np.sum(q[ks % 2 == 1]))
    worst["S6"] = max(worst["S6"], abs(podd - (1 - abs(np.vdot(phi, chi)) ** 2) / 2))
    if mu <= 1:
        worst["S8"] = max(worst["S8"], (1 - mu) - s[0] * s2[0])
    # odd self-pattern mass
    assert np.abs(s[ks % 2 == 1]).max() < 1e-12
print({k: float(v) for k, v in worst.items()}, "(all should be <= ~1e-15; id/S5/S6 are |errors|)")

# ---------------------------------------------------------------- 2. Lemma R by LP
print("== 2. Lemma R: min over laws (LP) of L - min(R1,R2), grid over (p0, mu) ==")


def lemmaR_minmargin(t, K=30, ng=81):
    lam, kap = 1 + 2 * t, (1 - t) / t
    k = np.arange(K + 1)
    h = kap * (lam ** k - 1.0)
    worst = np.inf; arg = None
    for p0 in np.linspace(0, 1, ng):
        for mu in np.linspace(0, 2.5, ng):
            Aeq = np.vstack([np.ones(K + 1), k, (k == 0).astype(float)])
            beq = np.array([1, mu, p0])
            Aub = (k % 2 == 1).astype(float)[None, :]
            r = linprog(h, A_ub=Aub, b_ub=[0.5], A_eq=Aeq, b_eq=beq, bounds=[(0, None)] * (K + 1), method="highs")
            if r.status != 0:
                continue
            R = min(1 - p0, 1 - np.sqrt(max(1 - mu, 0)))
            mg = r.fun - R
            if mg < worst:
                worst, arg = mg, (p0, mu, r.x[:4])
    return worst, arg


for t in [0.3, 0.5, 0.6, 2 / 3, 0.7, T2, 0.72, 0.75]:
    w, arg = lemmaR_minmargin(t)
    print(f"t={t:.4f}: min_(p0,mu) [L_min - R] = {w:+.3e} at p0={arg[0]:.3f} mu={arg[1]:.3f}")

# ---------------------------------------------------------------- 3. Theorem 1 families
print("== 3. SL_t / ST_t on families (gap must be <= 0 for t <= 1/sqrt2) ==")
for m in [1, 2, 3, 4, 5, 6, 7, 8]:
    for t in [2 / 3, T2, 0.75]:
        g1, g2, _ = sl_gaps(basis(2, m, [0] * m), W_state(m), 2, m, t)
        print(f"  (|0^m>,W_m) m={m} t={t:.4f}: SL gap {g1:+.5f} ST gap {g2:+.5f}  predicted t-sqrt((m+1)/2m)={t - np.sqrt((m + 1) / (2 * m)):+.5f}")
fams = []
for m in [2, 3, 4, 5, 6]:
    fams += [(f"GHZ+,GHZ- m={m}", ghz(m), ghz(m, sign=-1), m),
             (f"0^m,GHZ m={m}", basis(2, m, [0] * m), ghz(m), m),
             (f"W,Wbar(D_{m-1}) m={m}", W_state(m), dicke(m, m - 1), m),
             (f"D1,D2 m={m}", dicke(m, 1), dicke(m, 2), m),
             (f"0^m, D2 m={m}", basis(2, m, [0] * m), dicke(m, 2), m),
             (f"W, 0^m m={m}", W_state(m), basis(2, m, [0] * m), m)]
mx = -np.inf
for name, a, b, m in fams:
    for t in [0.5, 2 / 3, T2]:
        g1, g2, _ = sl_gaps(a, b, 2, m, t)
        mx = max(mx, g1, g2)
print("  max gap over Dicke/GHZ/W families, t in {.5,2/3,1/sqrt2}:", mx)

# ---------------------------------------------------------------- 4. adversarial
print("== 4. adversarial: maximise ST gap (stronger than SL) over (phi,chi) ==")


def adv(d, m, t, starts, which=1, seed=0):
    r = np.random.default_rng(seed)
    N = d ** m

    def unpack(x):
        p = x[:N] + 1j * x[N:2 * N]; c = x[2 * N:3 * N] + 1j * x[3 * N:]
        return p / np.linalg.norm(p), c / np.linalg.norm(c)

    def f(x):
        p, c = unpack(x)
        return -sl_gaps(p, c, d, m, t)[which]
    best = -np.inf; bx = None
    for s in range(starts):
        x0 = r.normal(size=4 * N)
        if s % 3 == 1:  # start near (product, W)
            p0 = basis(d, m, [0] * m); c0 = W_state(m, d) if d == 2 else rnd_vec(d, m, r)
            x0 = np.concatenate([p0.real, p0.imag, c0.real, c0.imag]) + 0.05 * r.normal(size=4 * N)
        res = minimize(f, x0, method="L-BFGS-B", options=dict(maxiter=400))
        if -res.fun > best:
            best, bx = -res.fun, res.x
    return best, unpack(bx)


for (d, m, st) in [(2, 1, 6), (2, 2, 8), (2, 3, 8), (2, 4, 6), (2, 5, 4), (3, 1, 6), (3, 2, 6), (3, 3, 3)]:
    for t in [2 / 3, T2]:
        b, (p, c) = adv(d, m, t, st, which=1, seed=m * 10 + d)
        print(f"  d={d} m={m} t={t:.4f}: max ST gap = {b:+.3e}   (|<phi|chi>|={abs(np.vdot(p, c)):.3f})")
for (d, m) in [(2, 3), (2, 4)]:
    b, _ = adv(d, m, 0.75, 4, which=1, seed=99)
    print(f"  control d={d} m={m} t=0.75: max ST gap = {b:+.3e} (>0 expected only for large m; m<=8 bounded by TWB C)")

# ---------------------------------------------------------------- 5. TWB Thm B / C chains
print("== 5. TWB Thm B (t<=1/2) and Thm C (t<=3/4, m<=4d/(d-1)) chains on random pairs ==")
wB = -np.inf; wC = -np.inf
for trial in range(200):
    d, m = [(2, 2), (2, 3), (2, 4), (3, 2), (3, 3), (2, 5)][trial % 6]
    phi, chi = rnd_vec(d, m, rng), rnd_vec(d, m, rng)
    if trial % 4 == 0:
        chi = kron_all([rnd_vec(d, 1, rng) for _ in range(m)])
    g1, _, _ = sl_gaps(phi, chi, d, m, 0.5)
    wB = max(wB, g1)
    if m <= 4 * d / (d - 1):
        g1, _, _ = sl_gaps(phi, chi, d, m, 0.75)
        wC = max(wC, g1)
print("  max SL gap at t=1/2:", wB, "  at t=3/4 (m in range):", wC)

# ---------------------------------------------------------------- 6. Theorem A + Corollary 2 end-to-end
print("== 6. TWB Thm A identity and SLT Cor 2 (product-cut frames), direct CGSL_tw / AH_tw ==")


def prodcut(Uc, Vc, phi, chi):
    return (np.kron(Uc[0], phi), np.kron(Uc[1], phi)), (np.kron(Vc[0], chi), np.kron(Vc[1], chi))


idw = 0; minc = np.inf; mina = np.inf; necw = 0
for trial in range(60):
    d, nc, m = [(2, 1, 2), (2, 1, 3), (3, 1, 2), (2, 2, 1), (2, 2, 2), (3, 2, 1), (2, 1, 4)][trial % 7]
    t = [2 / 3, T2, 0.5][trial % 3]
    Uc, Vc = rnd_frame(d, nc, rng), rnd_frame(d, nc, rng)
    if trial % 5 == 0:
        Vc = Uc
    phi, chi = rnd_vec(d, m, rng), rnd_vec(d, m, rng)
    if trial % 4 == 1:
        phi = basis(d, m, [0] * m); chi = W_state(m, d) if d == 2 else rnd_vec(d, m, rng)
    U, V = prodcut(Uc, Vc, phi, chi)
    n = nc + m
    Q = tw_quantities(U, V, d, n, t)
    Qc = tw_quantities(Uc, Vc, d, nc, t)
    S = spectator(phi, chi, d, m, t)
    e, Bs = S["e"], S["Bspec"]
    lhs = Q["F"] + 2 * Q["B"]
    rhs = (1 + e) * (Qc["F"] + 2 * Qc["B"]) + 2 * (e / t - Qc["B"] * (1 + e - Bs))
    idw = max(idw, abs(Q["F"] - (2 * e / t + (1 + e) * Qc["F"])), abs(Q["B"] - Qc["B"] * Bs), abs(lhs - rhs))
    minc = min(minc, Q["cgsl_slack"]); mina = min(mina, Q["ah_slack"])
    if nc == 1 and np.allclose(Uc[0], Vc[0]) and np.allclose(Uc[1], Vc[1]):
        sl = (1 - Bs) - (1 - t) * e / t
        necw = max(necw, abs(-Q["F"] / 2 - Q["B"] - sl), abs(-Q["gA"] / (2 * t) - Q["B"] - sl))
print(f"  identity errors (F, B, full identity): {idw:.2e}; min CGSL_tw slack {minc:+.3e}; min AH_tw slack {mina:+.3e}; necessity (excess==SL gap) err {necw:.1e}")

# adversarial end-to-end at t=1/sqrt2: two-site qubit core x 2-qubit spectator, all free
print("  adversarial: min CGSL_tw slack over (2-site qubit core) x (2-qubit spectator), t=1/sqrt2 and 2/3")


def adv_pc(t, d, nc, m, starts, seed):
    r = np.random.default_rng(seed)
    Nc, Nm = d ** nc, d ** m

    def unpack(x):
        i = 0
        def take(k):
            nonlocal i
            v = x[i:i + k] + 1j * x[i + k:i + 2 * k]; i += 2 * k; return v
        A = take(2 * Nc).reshape(Nc, 2); B = take(2 * Nc).reshape(Nc, 2)
        Uc = tuple(np.linalg.qr(A)[0].T); Vc = tuple(np.linalg.qr(B)[0].T)
        p = take(Nm); c = take(Nm)
        return Uc, Vc, p / np.linalg.norm(p), c / np.linalg.norm(c)

    def f(x):
        Uc, Vc, p, c = unpack(x)
        U, V = prodcut(Uc, Vc, p, c)
        return tw_quantities(U, V, d, nc + m, t)["cgsl_slack"]
    best = np.inf
    for s in range(starts):
        res = minimize(f, r.normal(size=2 * (4 * Nc + 2 * Nm)), method="L-BFGS-B", options=dict(maxiter=200))
        best = min(best, res.fun)
    return best


for t in [2 / 3, T2]:
    print(f"   t={t:.4f}: d=2 nc=1 m=3: {adv_pc(t, 2, 1, 3, 4, 1):+.3e};  d=2 nc=2 m=2: {adv_pc(t, 2, 2, 2, 3, 2):+.3e}")
