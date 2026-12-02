"""a6: extra adversarial / edge checks: SLT at d=4, Dicke-pair scan at m=8, Lemma R fine LP near the equality points,
OVR Prop 2 basis form, CGSL_2 sitewise at d=3 (the 2-site core input of SLT Cor 2), S1 edge cases (o=0, n_-=0, e=0)."""
import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from audlib import *
from scipy.optimize import minimize, linprog

rng = np.random.default_rng(53)
T2 = 1 / np.sqrt(2)


def st_gap(phi, chi, d, m, t):
    D = spectator(phi, chi, d, m, t)
    return (1 - np.sqrt(D["s"][0] * D["s2"][0])) - (1 - t) / t * D["e"], (1 - D["Bspec"]) - (1 - t) / t * D["e"]


print("== SLT at d=4 (m=1,2): random + adversarial ST gap ==")
mx = -np.inf
for _ in range(100):
    m = 1 + _ % 2
    mx = max(mx, st_gap(rnd_vec(4, m, rng), rnd_vec(4, m, rng), 4, m, T2)[0])
def advd4(m, seed):
    r = np.random.default_rng(seed); N = 4 ** m
    def f(x):
        p = x[:N] + 1j * x[N:2 * N]; c = x[2 * N:3 * N] + 1j * x[3 * N:]
        return -st_gap(p / np.linalg.norm(p), c / np.linalg.norm(c), 4, m, T2)[0]
    return max(-minimize(f, r.normal(size=4 * N), method="L-BFGS-B", options=dict(maxiter=300)).fun for _ in range(3))
print(f"  random max {mx:+.3e};  adversarial m=1 {advd4(1, 1):+.3e}, m=2 {advd4(2, 2):+.3e}")

print("== Dicke-pair scan at m = 8 (qubits), t = 1/sqrt2: max SL gap over all (D_k, D_l) and GHZ variants ==")
m = 8
best = (-np.inf, None)
Ds = [dicke(m, k) for k in range(m + 1)]
for k in range(m + 1):
    for l in range(m + 1):
        g = st_gap(Ds[k], Ds[l], 2, m, T2)[1]
        if g > best[0]:
            best = (g, (k, l))
for nm, a, b in [("GHZ+,GHZ-", ghz(m), ghz(m, sign=-1)), ("0,GHZ", Ds[0], ghz(m)), ("W,GHZ", Ds[1], ghz(m))]:
    g = st_gap(a, b, 2, m, T2)[1]
    if g > best[0]:
        best = (g, nm)
print(f"  max SL gap {best[0]:+.5f} at {best[1]}   (|0^8>,W_8) value t - sqrt(9/16) = {T2 - 0.75:+.5f}")

print("== Lemma R fine LP near the equality points (t = 1/sqrt2) ==")
t = T2; lam, kap = 1 + 2 * t, (1 - t) / t
K = 40; k = np.arange(K + 1); h = kap * (lam ** k - 1.0)
worst = np.inf
for p0 in np.concatenate([np.linspace(0.25, 0.35, 41), np.linspace(0.45, 0.55, 41)]):
    for mu in np.linspace(0.3, 1.2, 181):
        r = linprog(h, A_ub=[(k % 2 == 1).astype(float)], b_ub=[0.5], A_eq=np.vstack([np.ones(K + 1), k, (k == 0) * 1.0]), b_eq=[1, mu, p0], bounds=[(0, None)] * (K + 1), method="highs")
        if r.status == 0:
            worst = min(worst, r.fun - min(1 - p0, 1 - np.sqrt(max(1 - mu, 0))))
print(f"  min margin {worst:+.3e} (0 = tight, attained at p=(1/2,1/2,0) and p=(1-1/sqrt2,1/2,1/sqrt2-1/2))")
for p in [np.array([.5, .5, 0]), np.array([1 - T2, .5, T2 - .5])]:
    L = kap * (p @ (lam ** np.arange(3)) - 1); mu = p @ np.arange(3)
    print(f"  law {np.round(p, 4)}: L - R = {L - min(1 - p[0], 1 - np.sqrt(max(1 - mu, 0))):+.2e}")

print("== OVR Prop 2: g(A) = 2 min_{orthonormal bases} (sqrt(ab) - |z|) ==")
wlo = np.inf; wopt = 0
for trial in range(10):
    d, n = [(2, 2), (2, 3), (3, 2)][trial % 3]
    U, V = rnd_frame(d, n, rng), rnd_frame(d, n, rng)
    A = tw_quantities(U, V, d, n, 2 / 3)["A"]
    gA = g_w(A)
    def ce(x):
        W1, _ = np.linalg.qr((x[:4] + 1j * x[4:8]).reshape(2, 2)); W2, _ = np.linalg.qr((x[8:12] + 1j * x[12:]).reshape(2, 2))
        K2 = np.kron(W1, W2); B = K2.conj().T @ A @ K2
        return 2 * (np.sqrt(max(B[0, 0].real * B[3, 3].real, 0)) - abs(B[1, 2]))
    for _ in range(20):
        wlo = min(wlo, ce(rng.normal(size=16)) - gA)
    opt = min(minimize(ce, rng.normal(size=16), method="Nelder-Mead", options=dict(maxiter=6000, xatol=1e-10, fatol=1e-12)).fun for _ in range(6))
    wopt = max(wopt, abs(opt - gA))
print(f"  min over random bases [CE value - g(A)] = {wlo:+.3e} (>=0);  |min CE - g(A)| = {wopt:.1e}")

print("== CGSL_2(t) with sitewise budget at d = 3 (2-site core input to SLT Cor 2) ==")
def adv_cg2(d, t, starts, seed):
    r = np.random.default_rng(seed); N = d * d
    def f(x):
        U = tuple(np.linalg.qr((x[:2 * N] + 1j * x[2 * N:4 * N]).reshape(N, 2))[0].T)
        V = tuple(np.linalg.qr((x[4 * N:6 * N] + 1j * x[6 * N:]).reshape(N, 2))[0].T)
        return tw_quantities(U, V, d, 2, t)["cgsl_slack"]
    return min(minimize(f, r.normal(size=8 * N), method="L-BFGS-B", options=dict(maxiter=400)).fun for _ in range(starts))
for t in [2 / 3, T2, 1.0]:
    print(f"  t={t:.4f}: d=3 min CGSL_2 slack {adv_cg2(3, t, 5, 3):+.3e};  d=2 {adv_cg2(2, t, 5, 4):+.3e}")

print("== S1 edge cases ==")
def s1p(phi, c0, c1, d, m, t):
    kap = (1 - t) / t
    o = np.vdot(c0, c1)
    s = law(phi, phi, d, m)[0]; nu = law(c0, c1, d, m)[0]
    def E(x, y):
        X, Y = two_copy(phi, x, d, m), two_copy(phi, y, d, m)
        Z = Y.copy()
        for j in range(m):
            Z = Z + t * (Z - swapF(Z, j, m))
        return np.vdot(X, Z - Y)
    e0, e1, w = E(c0, c0).real, E(c1, c1).real, E(c0, c1)
    wh = np.exp(-1j * np.angle(o)) * w if abs(o) > 1e-14 else abs(w)
    return abs(o) - np.sqrt(s * nu) - kap / 2 * (np.sqrt(max(e0 * e1, 0)) + wh.real)
cases = []
m = 3
p = rnd_vec(2, m, rng); c0 = rnd_vec(2, m, rng); c1 = rnd_vec(2, m, rng); c1 -= c0 * np.vdot(c0, c1); c1 /= np.linalg.norm(c1)
cases.append(("o=0", p, c0, c1))
cases.append(("chi1 = e^{i.3} chi0 (n_-=0)", p, c0, np.exp(.3j) * c0))
z = basis(2, m, [0] * m); cases.append(("e0=0 (phi=chi0 product)", z, z, rnd_vec(2, m, rng)))
cases.append(("all equal product", z, z, z))
cases.append(("phi product, chi0,chi1 = GHZ+-", z, ghz(m), ghz(m, sign=-1)))
for nm, a, b, c in cases:
    print(f"  {nm:32s}: S1+ gap {s1p(a, b, c, 2, m, T2):+.3e}")

print("== control: AH_tw on random GENERIC frames (outside all proved classes) ==")
mn = np.inf
for trial in range(40):
    d, n = [(2, 3), (2, 4), (3, 3)][trial % 3]
    mn = min(mn, tw_quantities(rnd_frame(d, n, rng), rnd_frame(d, n, rng), d, n, 2 / 3)["ah_slack"])
print(f"  min AH_tw slack (random generic) {mn:+.3e}")
