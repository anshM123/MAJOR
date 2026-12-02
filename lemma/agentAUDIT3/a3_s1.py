"""a3: agentS1 Theorem 2 (S1+), Theorem 4 (one-sided product, one-site core), Corollary 2.1."""
import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from audlib import *
from scipy.optimize import minimize

rng = np.random.default_rng(23)
T2 = 1 / np.sqrt(2)


def G_apply(X, n, t, off=0):
    for j in range(n):
        X = X + t * (X - swapF(X, j, n, off))
    return X


def Ahat(phi, x, y, d, m, t):
    """<phi x| G - 1 |phi y>  (x,y unnormalised)"""
    X, Y = two_copy(phi, x, d, m), two_copy(phi, y, d, m)
    return np.vdot(X, G_apply(Y, m, t) - Y)


def s1_terms(phi, c0, c1, d, m, t):
    kap = (1 - t) / t
    o = np.vdot(c0, c1)
    s = law(phi, phi, d, m); nu = law(c0, c1, d, m)
    ks = np.array([popcount(T) for T in range(2 ** m)])
    e0 = Ahat(phi, c0, c0, d, m, t).real; e1 = Ahat(phi, c1, c1, d, m, t).real
    w = Ahat(phi, c0, c1, d, m, t)
    what = np.exp(-1j * np.angle(o)) * w if abs(o) > 1e-14 else abs(w)
    Bnu = sum(t ** ks[E] * np.sqrt(max(s[E], 0) * max(nu[E], 0)) for E in range(2 ** m) if ks[E] % 2 == 0)
    base = np.sqrt(max(s[0] * nu[0], 0))
    g_plus = abs(o) - base - kap / 2 * (np.sqrt(max(e0 * e1, 0)) + np.real(what))
    g_e = abs(o) - base - kap * np.sqrt(max(e0 * e1, 0))
    g_1 = abs(o) - Bnu - kap * np.sqrt(max(e0 * e1, 0))
    return g_plus, g_e, g_1, dict(o=o, s=s, nu=nu, e0=e0, e1=e1, w=w)


print("== Theorem 2: (S1+) <= (S1e) <= (S1) gaps (must be <= 0) on random / structured triples ==")
mx = np.array([-np.inf] * 3); ordw = -np.inf; starw = -np.inf
for trial in range(600):
    d, m = [(2, 1), (2, 2), (2, 3), (2, 4), (3, 1), (3, 2), (2, 5)][trial % 7]
    t = [0.3, 0.5, 2 / 3, 0.7, T2][trial % 5]
    kind = trial % 6
    phi = rnd_vec(d, m, rng) if kind != 1 else kron_all([rnd_vec(d, 1, rng) for _ in range(m)])
    c0, c1 = rnd_vec(d, m, rng), rnd_vec(d, m, rng)
    if kind == 2:
        c1 = c0 + 0.05 * rnd_vec(d, m, rng); c1 /= np.linalg.norm(c1)
    if kind == 3 and d == 2 and m >= 2:
        dl = 1e-3
        phi = basis(2, m, [0] * m)
        c0 = np.sqrt(.5 + dl) * basis(2, m, [0] * m) + np.sqrt(.5 - dl) * basis(2, m, [1] * m)
        c1 = np.sqrt(.5 + dl) * basis(2, m, [0] * m) - np.sqrt(.5 - dl) * basis(2, m, [1] * m)
    if kind == 4 and d == 2:
        phi = basis(2, m, [0] * m); c0 = W_state(m); c1 = W_state(m) if trial % 2 else dicke(m, max(m - 1, 1))
    if kind == 5:
        c1 = c0.copy()
    gp, ge, g1, D = s1_terms(phi, c0, c1, d, m, t)
    mx = np.maximum(mx, [gp, ge, g1])
    ordw = max(ordw, ge - gp, g1 - ge)  # S1+ strongest: gap(S1+) >= gap(S1e) >= gap(S1)
    # (star): for random alpha, beta
    kap = (1 - t) / t
    o = D["o"]; ph = np.exp(-1j * np.angle(o)) if abs(o) > 0 else 1
    for _ in range(3):
        al, be = rng.uniform(0.1, 3, 2)
        pp = al * c0 + be * ph * c1; pm = al * c0 - be * ph * c1
        npl, nmi = np.vdot(pp, pp).real, np.vdot(pm, pm).real
        sp = law(pp / np.sqrt(npl), pp / np.sqrt(npl), d, m)[0]
        sm = law(pm / np.sqrt(nmi), pm / np.sqrt(nmi), d, m)[0] if nmi > 1e-14 else 0
        s0 = D["s"][0]
        lhs = 4 * al * be * (abs(o) - np.sqrt(s0 * D["nu"][0]))
        mid = npl * (1 - np.sqrt(s0 * sp)) - nmi * (1 - np.sqrt(s0 * sm))
        rhs = kap * Ahat(phi, pp, pp, d, m, t).real
        starw = max(starw, lhs - mid, mid - rhs)
print(f"  max gaps (S1+, S1e, S1) = {mx};  ordering violation {ordw:+.2e};  (star) chain violation {starw:+.2e}")

print("== adversarial: maximise (S1+) gap ==")


def adv_s1(d, m, t, starts, seed):
    r = np.random.default_rng(seed); N = d ** m

    def unpack(x):
        vs = [x[2 * k * N:(2 * k + 1) * N] + 1j * x[(2 * k + 1) * N:(2 * k + 2) * N] for k in range(3)]
        return [v / np.linalg.norm(v) for v in vs]

    def f(x):
        p, a, b = unpack(x)
        return -s1_terms(p, a, b, d, m, t)[0]
    best = -np.inf
    for s in range(starts):
        x0 = r.normal(size=6 * N)
        if s % 2 == 1 and d == 2:
            p0, a0 = basis(2, m, [0] * m), W_state(m)
            x0 = np.concatenate([p0.real, p0.imag, a0.real, a0.imag, a0.real, a0.imag]) + 0.05 * r.normal(size=6 * N)
        res = minimize(f, x0, method="L-BFGS-B", options=dict(maxiter=400))
        best = max(best, -res.fun)
    return best


for (d, m) in [(2, 1), (2, 2), (2, 3), (2, 4), (3, 1), (3, 2)]:
    print(f"  d={d} m={m}: t=2/3 max S1+ gap {adv_s1(d, m, 2 / 3, 6, m + 10 * d):+.3e};  t=1/sqrt2 {adv_s1(d, m, T2, 6, m + 20 * d):+.3e}")
for m in [6, 8, 10, 12]:
    g = s1_terms(basis(2, m, [0] * m), W_state(m), W_state(m), 2, m, 0.75)[2] if m <= 10 else None
    if g is not None:
        print(f"  sharpness: (|0^m>,W,W) t=0.75 m={m}: S1 gap {g:+.4f}, predicted {0.75 - np.sqrt((m + 1) / (2 * m)):+.4f}")


# ------------------------------------------------------------------ Theorem 4
print("== Theorem 4: M-expansion identity and g(A) >= -2t sqrt(sig^U_c sig^V_c) ==")


def thm4_frame(d, m, rng, Vkind=0, rot=False):
    phi = rnd_vec(d, m, rng)
    a0, a1 = basis(d, 1, [0]), basis(d, 1, [1])
    if rot:
        W, _ = np.linalg.qr(rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d)))
        a0, a1 = W[:, 0], W[:, 1]
    U = (np.kron(a0, phi), np.kron(a1, phi))
    n = m + 1
    if Vkind == 0:
        V = rnd_frame(d, n, rng)
    elif Vkind == 1:  # half-spectator perturbed
        c0, c1 = rnd_vec(d, m, rng), rnd_vec(d, m, rng)
        v0 = np.kron(basis(d, 1, [0]), c0) + 0.2 * rnd_vec(d, n, rng)
        v1 = np.kron(basis(d, 1, [1]), c1) + 0.2 * rnd_vec(d, n, rng)
        Q, _ = np.linalg.qr(np.column_stack([v0, v1])); V = (Q[:, 0], Q[:, 1])
    else:  # F1-W like
        phi = W_state(m) if d == 2 else phi
        U = (np.kron(a0, phi), np.kron(a1, phi))
        V = (np.kron(basis(d, 1, [0]), basis(d, m, [0] * m)), np.kron(basis(d, 1, [1]), basis(d, m, [0] * m)))
    return U, V, phi


def m_expansion(U, V, phi, d, m, t, M):
    chi = [V[l].reshape(d, d ** m) for l in range(2)]  # chi[l][i] = chi_{l,i}
    eta = [[sum(np.conj(M[k, l]) * chi[l][i] for l in range(2)) for i in range(d)] for k in range(2)]
    zeta = eta[0][0] + eta[1][1]
    E = lambda x: Ahat(phi, x, x, d, m, t).real
    val = t * sum(np.vdot(eta[k][i], eta[k][i]).real for k in range(2) for i in range(d)) - t * np.vdot(zeta, zeta).real \
        + (1 + t) * sum(E(eta[k][i]) for k in range(2) for i in range(d)) - t * E(zeta)
    return val


wid = 0; wb = np.inf; wsym = np.inf
for trial in range(120):
    d, m = [(2, 1), (2, 2), (2, 3), (3, 1), (3, 2)][trial % 5]
    t = [0.5, 2 / 3, T2][trial % 3]
    U, V, phi = thm4_frame(d, m, rng, Vkind=trial % 3, rot=(trial % 4 == 3))
    n = m + 1
    Q = tw_quantities(U, V, d, n, t)
    sU, sV = sigma_law(U, d, n), sigma_law(V, d, n)
    bound = -2 * t * np.sqrt(sU[1] * sV[1])  # mask 1 = {site 0} = core site c
    wb = min(wb, Q["gA"] - bound)
    wsym = min(wsym, Q["ah_slack"])
    if trial % 4 != 3:
        M = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2)); M /= np.sqrt(np.linalg.det(M))
        lhs = np.vdot(M.reshape(4), PGamma(Q["A"]) @ M.reshape(4)).real
        wid = max(wid, abs(lhs - m_expansion(U, V, phi, d, m, t, M)))
    # swapped roles
    Qs = tw_quantities(V, U, d, n, t)
    wsym = min(wsym, Qs["ah_slack"])
print(f"  identity err {wid:.2e};  min [g(A) + 2t sqrt(sig_c sig_c)] = {wb:+.3e};  min AH_tw slack (both orders) {wsym:+.3e}")

print("== adversarial Theorem 4: minimise g(A) + 2t sqrt(sig^U_c sig^V_c) over phi, V ==")


def adv_t4(d, m, t, starts, seed):
    r = np.random.default_rng(seed); n = m + 1; Nm, N = d ** m, d ** n

    def unpack(x):
        p = x[:Nm] + 1j * x[Nm:2 * Nm]; p /= np.linalg.norm(p)
        B = (x[2 * Nm:2 * Nm + 2 * N] + 1j * x[2 * Nm + 2 * N:]).reshape(N, 2)
        Q, _ = np.linalg.qr(B)
        U = (np.kron(basis(d, 1, [0]), p), np.kron(basis(d, 1, [1]), p))
        return U, (Q[:, 0], Q[:, 1])

    def f(x):
        U, V = unpack(x)
        Q = tw_quantities(U, V, d, n, t)
        sU, sV = sigma_law(U, d, n), sigma_law(V, d, n)
        return Q["gA"] + 2 * t * np.sqrt(max(sU[1] * sV[1], 0))
    best = np.inf
    for s in range(starts):
        res = minimize(f, r.normal(size=2 * Nm + 4 * N), method="L-BFGS-B", options=dict(maxiter=300))
        best = min(best, res.fun)
    return best


for (d, m) in [(2, 1), (2, 2), (3, 1), (2, 3)]:
    print(f"  d={d} m={m}: t=2/3 min {adv_t4(d, m, 2 / 3, 4, m + d):+.3e};  t=1/sqrt2 min {adv_t4(d, m, T2, 4, 3 * m + d):+.3e}")

print("== Corollary 2.1: half-spectator frames, direct AH_tw slack ==")
mn = np.inf
for trial in range(60):
    d, m = [(2, 1), (2, 2), (2, 3), (3, 1), (3, 2), (2, 4)][trial % 6]
    t = [2 / 3, T2][trial % 2]
    phi = rnd_vec(d, m, rng); c0, c1 = rnd_vec(d, m, rng), rnd_vec(d, m, rng)
    if trial % 5 == 0 and d == 2:
        phi, c0, c1 = basis(2, m, [0] * m), W_state(m), W_state(m)
    k0, k1 = basis(d, 1, [0]), basis(d, 1, [1])
    Q = tw_quantities((np.kron(k0, phi), np.kron(k1, phi)), (np.kron(k0, c0), np.kron(k1, c1)), d, m + 1, t)
    mn = min(mn, Q["ah_slack"])
print(f"  min AH_tw slack {mn:+.3e}")
