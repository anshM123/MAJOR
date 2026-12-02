"""a4: agentSHD  Prop 1.1 (pattern identity, PSD -> c1, indefinite -> c3), Lemma 3.1 (thinning),
Theorem P (product vector in range => SV_n, incl. kappa=0 branch), Theorem Sp.  SV is evaluated DIRECTLY from partial traces."""
import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from audlib import *
from scipy.optimize import minimize
from math import comb

rng = np.random.default_rng(31)
t = 2 / 3; lam = 1 + 2 * t; s = 2 / 5
c1 = lambda k: (-1) ** k * (lam ** k - 1) + 2 * t * (k % 2)
c2 = lambda k: (-1) ** k * (lam ** k - 1) + 2 * t ** k * (k % 2)
c3 = lambda k: (-1) ** k * (lam ** k - 1) - 2 * t * (k % 2)


def ptrace_norm2(C, d, n, J):
    T = C.reshape((d,) * (2 * n))
    keep = [j for j in range(n) if j not in J]
    # trace out J: einsum
    letters = 'abcdefghijklmnopqrstuvwxyz'
    rows = [letters[j] for j in range(n)]
    cols = [letters[n + j] if j in keep else letters[j] for j in range(n)]
    out = ''.join(letters[j] for j in keep) + ''.join(letters[n + j] for j in keep)
    R = np.einsum(''.join(rows) + ''.join(cols) + '->' + out, T)
    return np.sum(np.abs(R) ** 2)


def q_direct(C, d, n):
    return sum((-s) ** len(J) * ptrace_norm2(C, d, n, J) for r in range(n + 1) for J in __import__('itertools').combinations(range(n), r))


def sv_slack(C, d, n):
    sv = np.linalg.svd(C, compute_uv=False)
    return q_direct(C, d, n) - (3 / 5) ** (n - 1) * (np.sum(sv ** 2) - (2 / 5) * np.sum(sv) ** 2)


def pT_op(C, d, n):
    """p_T(C) = Tr[Pi_T (C (x) C)] for Hermitian C (via eigen-decomposition)."""
    w, Vv = np.linalg.eigh(C)
    idx = [i for i in range(len(w)) if abs(w[i]) > 1e-12]
    vecs, coef = [], []
    for i in idx:
        for k in idx:
            vecs.append(two_copy(Vv[:, i], Vv[:, k], d, n)); coef.append(w[i] * w[k])
    G = pattern_grams(vecs, d, n)
    return np.array([sum(coef[a] * G[T, a, a].real for a in range(len(vecs))) for T in range(2 ** n)])


def Phi(c, p, n):
    return sum(c(popcount(T)) * p[T] for T in range(2 ** n))


print("== Prop 1.1: (5/3)^n [q_n - (3/5)^n(a^2+b^2-(4/3)ab)] == Phi_c1 (PSD) / Phi_c3 (indefinite) ==")
werr = 0
for trial in range(24):
    d, n = [(2, 2), (2, 3), (3, 2), (2, 4), (3, 3)][trial % 5]
    u0, u1 = rnd_frame(d, n, rng)
    a, b = rng.uniform(0.1, 2, 2)
    sign = 1 if trial % 2 == 0 else -1
    C = a * np.outer(u0, u0.conj()) + sign * b * np.outer(u1, u1.conj())
    lhs = (5 / 3) ** n * (q_direct(C, d, n) - (3 / 5) ** n * (a * a + b * b - (4 / 3) * a * b))
    p = pT_op(C, d, n)
    rhs = Phi(c1 if sign > 0 else c3, p, n)
    werr = max(werr, abs(lhs - rhs) / max(1, abs(lhs)))
    # also SV slack identity: (5/3)^n * sv_slack = Phi
    werr = max(werr, abs((5 / 3) ** n * sv_slack(C, d, n) - rhs) / max(1, abs(rhs)))
print(f"  max relative error {werr:.2e}")

print("== Lemma 3.1 thinning: q(pi,w)_T formula and Phi_c(pi pi^+, w w^+) = sum |w_x|^2 g_c(|E(x)|) ==")
gform = {
    'c1': lambda mm: t + (-t) ** mm if mm else 0.0,
    'c2': lambda mm: ((-t) ** mm + ((1 + t) ** mm - (1 - t) ** mm) / 2 ** mm) if mm else 0.0,
    'c3': lambda mm: (-t) ** mm - t if mm else 0.0}
werr = 0; gsign = []
for mm in range(0, 12):
    for nm, c in [('c1', c1), ('c2', c2), ('c3', c3)]:
        gdef = 2.0 ** (-mm) * sum(comb(mm, k) * c(k) for k in range(mm + 1))
        werr = max(werr, abs(gdef - gform[nm](mm)))
    gsign.append((gform['c1'](mm) >= -1e-15, gform['c2'](mm) >= -1e-15, gform['c3'](mm) <= 1e-15))
print(f"  closed forms err {werr:.2e}; sign pattern holds for m=0..11: {all(all(x) for x in gsign)}")
werr = 0
for trial in range(20):
    d, n = [(2, 3), (3, 2), (2, 4), (3, 3)][trial % 4]
    zs = [rnd_vec(d, 1, rng) for _ in range(n)]
    pi = kron_all(zs)
    w = rnd_vec(d, n, rng) * rng.uniform(0.3, 2)
    q = law(pi, w, d, n) if False else pattern_grams([two_copy(pi, w, d, n)], d, n)[:, 0, 0].real
    # basis with |0>_j = z_j
    Bs = []
    for z in zs:
        M = np.column_stack([z] + [rng.normal(size=d) + 1j * rng.normal(size=d) for _ in range(d - 1)])
        Qm, _ = np.linalg.qr(M); Qm[:, 0] *= np.vdot(Qm[:, 0], z) / abs(np.vdot(Qm[:, 0], z)); Bs.append(Qm)
    BB = kron_all([np.array([1.0])]) if False else Bs[0]
    for Bm in Bs[1:]:
        BB = np.kron(BB, Bm)
    wx = BB.conj().T @ w
    idx = np.array(list(np.ndindex(*(d,) * n)))
    Emask = [sum(1 << j for j in range(n) if x[j] != 0) for x in idx]
    qf = np.zeros(2 ** n)
    for i in range(d ** n):
        for T in range(2 ** n):
            if T & Emask[i] == T:
                qf[T] += abs(wx[i]) ** 2 * 2.0 ** (-popcount(Emask[i]))
    werr = max(werr, np.abs(q - qf).max())
    for nm, c in [('c1', c1), ('c2', c2), ('c3', c3)]:
        lhs = sum(c(popcount(T)) * q[T] for T in range(2 ** n))
        rhs = sum(abs(wx[i]) ** 2 * gform[nm](popcount(Emask[i])) for i in range(d ** n))
        werr = max(werr, abs(lhs - rhs))
print(f"  thinning law / Phi errors {werr:.2e}")


# ------------------------------------------------------------------ Theorem P
def C_with_product(d, n, rng, kind):
    pi = kron_all([rnd_vec(d, 1, rng) for _ in range(n)])
    y = rnd_vec(d, n, rng); y = y - pi * np.vdot(pi, y); y /= np.linalg.norm(y)
    if kind == 'psd':
        X = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2)); H = X @ X.conj().T
    elif kind == 'indef':
        X = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2)); H = X + X.conj().T
        if np.linalg.det(H).real > 0:
            H = H - (np.max(np.linalg.eigvalsh(H)) + 0.3) * np.eye(2) if np.trace(H).real > 0 else H + (abs(np.min(np.linalg.eigvalsh(H))) + 0.3) * np.eye(2)
    elif kind == 'kappa0':  # C = pi y^+ + y pi^+  : <pi|C^+|pi> = 0
        H = np.array([[0, 1], [1, 0]], dtype=complex)
    Bm = np.column_stack([pi, y])
    return Bm @ H @ Bm.conj().T


print("== Theorem P: SV_n slack (direct partial traces) for Hermitian rank-2 C with product vector in range ==")
for kind in ['psd', 'indef', 'kappa0']:
    mn = np.inf
    for trial in range(30):
        d, n = [(2, 2), (2, 3), (3, 2), (2, 4), (3, 3)][trial % 5]
        C = C_with_product(d, n, rng, kind)
        mn = min(mn, sv_slack(C, d, n) / np.sum(np.abs(C) ** 2))
    print(f"  {kind:7s}: min SV slack / ||C||^2 = {mn:+.3e}")
# named: GHZ+-, W-core, |0^n> +- W
for n in [3, 4, 5]:
    z = basis(2, n, [0] * n); o = basis(2, n, [1] * n); W = W_state(n)
    for nm, (x, y) in [('GHZ', (z, o)), ('Wcore', (z, W)), ('0+-W', ((z + W) / np.sqrt(2), (z - W) / np.sqrt(2)))]:
        for sg in [1, -1]:
            C = np.outer(x, x.conj()) + sg * np.outer(y, y.conj())
            print(f"  n={n} {nm:5s} sign={sg:+d}: SV slack {sv_slack(C, 2, n):+.5f}")

print("== adversarial Theorem P: minimise SV slack/||C||^2 over (product pi, y, Hermitian 2x2 H) ==")


def adv_P(d, n, kind, starts, seed):
    r = np.random.default_rng(seed); N = d ** n

    def build(x):
        i = 0; zs = []
        for j in range(n):
            v = x[i:i + d] + 1j * x[i + d:i + 2 * d]; i += 2 * d; zs.append(v / np.linalg.norm(v))
        pi = kron_all(zs)
        y = x[i:i + N] + 1j * x[i + N:i + 2 * N]; i += 2 * N
        y = y - pi * np.vdot(pi, y); y /= np.linalg.norm(y)
        h = x[i:i + 4]
        H = np.array([[h[0], h[2] + 1j * h[3]], [h[2] - 1j * h[3], h[1]]])
        if kind == 'psd':
            H = H @ H.conj().T
        Bm = np.column_stack([pi, y])
        return Bm @ H @ Bm.conj().T

    def f(x):
        C = build(x)
        nn = np.sum(np.abs(C) ** 2)
        return sv_slack(C, d, n) / nn if nn > 1e-12 else 1.0
    best = np.inf
    for st in range(starts):
        res = minimize(f, r.normal(size=2 * n * d + 2 * N + 4), method="L-BFGS-B", options=dict(maxiter=300))
        best = min(best, res.fun)
    return best


for (d, n) in [(2, 3), (3, 2), (2, 4), (3, 3)]:
    print(f"  d={d} n={n}: psd min {adv_P(d, n, 'psd', 3, n + d):+.3e};  hermitian (any sign) min {adv_P(d, n, 'herm', 3, 2 * n + d):+.3e}")

# ------------------------------------------------------------------ Theorem Sp
print("== Theorem Sp: C = C_c (x) phi phi^+ identities (c1, c2, c3) ==")
werr = 0; mnSp = np.inf
for trial in range(18):
    d, nc, m = [(2, 2, 1), (2, 2, 2), (3, 2, 1), (2, 3, 1), (2, 1, 2), (2, 1, 3)][trial % 6]
    sign = 1 if trial % 2 == 0 else -1
    u0, u1 = rnd_frame(d, nc, rng)
    a, b = rng.uniform(0.2, 2, 2)
    Cc = a * np.outer(u0, u0.conj()) + sign * b * np.outer(u1, u1.conj())
    phi = rnd_vec(d, m, rng)
    C = np.kron(Cc, np.outer(phi, phi.conj()))
    n = nc + m
    p = pT_op(C, d, n); pc = pT_op(Cc, d, nc)
    sphi = law(phi, phi, d, m)
    EL = sum(sphi[T] * lam ** popcount(T) for T in range(2 ** m))
    ELt = sum(sphi[T] * (lam ** popcount(T) - t ** popcount(T)) for T in range(2 ** m))
    nC = np.sum(np.abs(Cc) ** 2); s1s2 = a * b
    Ot = sum(t ** popcount(T) * pc[T] for T in range(2 ** nc) if popcount(T) % 2)
    if sign > 0:
        werr = max(werr, abs(Phi(c2, p, n) - (EL * Phi(c2, pc, nc) + (EL - 1) * nC - 2 * ELt * Ot)))
        werr = max(werr, abs(Phi(c1, p, n) - (EL * Phi(c1, pc, nc) + (EL - 1) * (nC - 2 * t * s1s2))))
        hM = sum(sphi[T] * ((1 - t) * lam ** popcount(T) - 1 + t ** (popcount(T) + 1)) for T in range(2 ** m))
        mnSp = min(mnSp, Phi(c2, p, n) - EL * Phi(c2, pc, nc) - 2 * s1s2 * hM)
    else:
        werr = max(werr, abs(Phi(c3, p, n) - (EL * Phi(c3, pc, nc) + (EL - 1) * (a * a + b * b - 2 * t * s1s2))))
print(f"  identity errors {werr:.2e};  min [Phi_c2(C) - E[lam^M]Phi_c2(C_c) - 2 s1 s2 E h(M)] = {mnSp:+.3e} (>=0)")
