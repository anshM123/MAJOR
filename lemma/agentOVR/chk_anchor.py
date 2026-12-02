"""Checks for PROOF.md, Theorem 1 (common product anchor) and Lemma 1 (anchor lemma).
Tags [L1], [L1id], [A1]..[A6], [T1] refer to PROOF.md.
"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import itertools, numpy as np, torch
import ovr, twb
rng = np.random.default_rng(7)
t_list = [0.3, 0.5, 2 / 3, 1 / np.sqrt(2), 0.9, 1.0]

# ---------------- Lemma 1 (anchor lemma) ----------------
worst_L1 = 0; worst_id = 0; worst_eq = 0
for trial in range(4000):
    r = rng.integers(1, 4)
    Z = rng.standard_normal((4, r)) + 1j * rng.standard_normal((4, r)); Z[0] = 0
    if trial % 4 == 0: Z = Z * rng.exponential(1, size=(4, 1))
    P = Z @ Z.conj().T
    g = ovr.gval(P); c = P[1, 2]
    worst_L1 = min(worst_L1, g + 2 * abs(c))            # g >= -2|c|      (should be >= 0)
    worst_eq = max(worst_eq, abs(g + 2 * abs(c)))        # equality g = -2|c|
    # identity  <m|P^Gamma|m> = <w|P|w> + 2 Re( c e^{2i theta} conj(det M) )
    m = rng.standard_normal(4) + 1j * rng.standard_normal(4)
    PG = P.reshape(2, 2, 2, 2).transpose(0, 3, 2, 1).reshape(4, 4)
    lhs = np.vdot(m, PG @ m).real
    th = np.angle(m[3]); w = np.array([0, m[1], np.conj(m[2]) * np.exp(2j * th), m[3]])
    detM = m[0] * m[3] - m[1] * m[2]
    rhs = np.vdot(w, P @ w).real + 2 * (c * np.exp(2j * th) * np.conj(detM)).real
    worst_id = max(worst_id, abs(lhs - rhs))
print(f'[L1]   min over 4000 random P>=0 with P|00>=0 of g(P)+2|P_01,10| = {worst_L1:+.2e}  (>= 0 up to round-off)')
print(f'[L1eq] max |g(P) + 2|P_01,10||                                  = {worst_eq:.2e}  (equality)')
print(f'[L1id] max |<m|P^G|m> - <w|P|w> - 2Re(c e^(2i th) conj det M)|   = {worst_id:.2e}')

# ---------------- anchored frames ----------------
def rand_unitary(d):
    Z = rng.standard_normal((d, d)) + 1j * rng.standard_normal((d, d)); Q, R = np.linalg.qr(Z)
    return Q * (np.diag(R) / abs(np.diag(R)))

def anchored_frame(n, d, kind):
    """returns u0,u1,v0,v1 (flat, d^n) with u0 = v0 = z product, plus local unitaries W (W_j|0> = z_j)."""
    W = [rand_unitary(d) for _ in range(n)] if kind != 'struct' else [np.eye(d)] * n
    D = d ** n
    def rv(sparse):
        c = rng.standard_normal(D) + 1j * rng.standard_normal(D)
        if sparse:   # few excitations: keep only x with |supp x| <= sparse
            for i in range(D):
                x = np.unravel_index(i, (d,) * n)
                if sum(1 for a in x if a) > sparse: c[i] = 0
        c[0] = 0; return c / np.linalg.norm(c)
    sp = {'rand': 0, 'sp1': 1, 'sp2': 2}.get(kind, 0)
    c1 = rv(sp); d1 = rv(sp) if rng.random() < 0.7 else c1 * 1.0
    Wt = W[0]
    for j in range(1, n): Wt = np.kron(Wt, W[j])
    e0 = np.zeros(D, complex); e0[0] = 1
    return Wt @ e0, Wt @ c1, Wt @ e0, Wt @ d1, Wt, c1, d1

def supp(i, n, d):
    return tuple(j for j, a in enumerate(np.unravel_index(i, (d,) * n)) if a)

worst = {k: 0.0 for k in ['A1', 'A2', 'A3', 'A4cg', 'A4ah', 'A4b', 'T1', 'T1ah']}
count = 0
for n, d in [(2, 2), (3, 2), (4, 2), (5, 2), (6, 2), (2, 3), (3, 3), (4, 3)]:
    for trial in range(6 if n < 6 else 3):
        kind = ['rand', 'sp1', 'sp2'][trial % 3]
        u0, u1, v0, v1, Wt, c, dd = anchored_frame(n, d, kind)
        U, V = twb.frame_np(u0, u1, v0, v1, n, d)
        P, DU, DV = twb.fast(U, V, n)
        Q, sU, sV = [x.numpy() for x in ovr.law_t(U, V, n)]
        D = d ** n
        sup = [supp(i, n, d) for i in range(D)]
        for S in twb.nonempty(n):
            PS = P[S].numpy()
            worst['A1'] = max(worst['A1'], np.abs(PS[0, :]).max(), np.abs(PS[:, 0]).max())
            pred = (-1) ** len(S) * sum(np.conj(dd[i]) * c[i] for i in range(D) if sup[i] == S)
            worst['A2'] = max(worst['A2'], abs(PS[1, 2] - pred))
        for K in DU:
            m = ovr.tup2mask(K)
            pU = sum(abs(c[i]) ** 2 * 2.0 ** (1 - len(sup[i])) for i in range(1, D) if set(K) <= set(sup[i]))
            pV = sum(abs(dd[i]) ** 2 * 2.0 ** (1 - len(sup[i])) for i in range(1, D) if set(K) <= set(sup[i]))
            worst['A3'] = max(worst['A3'], abs(sU[m] - pU), abs(sV[m] - pV))
        for t in t_list:
            B = ovr.Bt(sU, sV, n, t)
            mid = sum(abs(c[i] * dd[i]) * t ** (len(sup[i]) - 1) for i in range(1, D))
            Bx = sum(abs(c[i] * dd[i]) * 2.0 ** (-len(sup[i])) * ((1 + t) ** len(sup[i]) - (1 - t) ** len(sup[i])) / t
                     for i in range(1, D))
            F = sum(t ** (len(S) - 1) * ovr.gval(P[S].numpy()) for S in twb.nonempty(n))
            gA = ovr.gval(ovr.Aop(Q, n, t)) / t
            worst['A4cg'] = min(worst['A4cg'], F + 2 * mid)       # CGSL LHS >= -2 mid
            worst['A4ah'] = min(worst['A4ah'], gA + 2 * mid)      # AH  LHS >= -2 mid
            worst['A4b'] = min(worst['A4b'], B - Bx, Bx - mid)    # B >= Bx >= mid
            worst['T1'] = min(worst['T1'], F + 2 * B)
            worst['T1ah'] = min(worst['T1ah'], gA + 2 * B)
        count += 1
print(f'anchored frames tested: {count} (n=2..6 d=2, n=2..4 d=3; random local bases, dense and sparse u1,v1), t in {np.round(t_list,3).tolist()}')
print(f'[A1]  max |row/col 00 of P_S|                                   = {worst["A1"]:.2e}')
print(f'[A2]  max |(P_S)_01,10 - (-1)^|S| sum_(supp x=S) conj(d_x) c_x|  = {worst["A2"]:.2e}')
print(f'[A3]  max |sigma^U_K - sum_(x: K in supp x) |c_x|^2 2^(1-|x|)|    = {worst["A3"]:.2e}')
print(f'[A4]  min (sum_S t^(|S|-1) g(P_S) + 2 sum_x |c_x d_x| t^(|x|-1)) = {worst["A4cg"]:+.2e}   (>= 0)')
print(f'[A4]  min (g(A)/t + 2 sum_x |c_x d_x| t^(|x|-1))                 = {worst["A4ah"]:+.2e}   (>= 0)')
print(f'[A5]  min (B_t - Bx, Bx - sum_x|c d|t^(|x|-1))                   = {worst["A4b"]:+.2e}   (>= 0)')
print(f'[T1]  min CGSL_tw slack  F + 2B_t                                 = {worst["T1"]:+.2e}   (>= 0)')
print(f'[T1]  min AH_tw slack    g(A)/t + 2B_t                            = {worst["T1ah"]:+.2e}   (>= 0)')

# binomial inequality (A5):  (1+t)^k - (1-t)^k >= (2t)^k
ts = np.linspace(0, 1, 1001); mm = min(((1 + ts) ** k - (1 - ts) ** k - (2 * ts) ** k).min() for k in range(1, 40))
print(f'[A5b] min_(t in [0,1], 1<=k<40) (1+t)^k-(1-t)^k-(2t)^k            = {mm:+.2e}   (>= 0)')

# equality cases (A6)
for n in [3, 5, 7]:
    for nm, f in [('Wcore', (ovr.zeros(n), ovr.wst(n), ovr.zeros(n), ovr.wst(n))),
                  ('onesite', (ovr.ket('0' * n), ovr.ket('1' + '0' * (n - 1)), ovr.ket('0' * n), ovr.ket('1' + '0' * (n - 1)))),
                  ('GHZ', (ovr.ket('0' * n), ovr.ket('1' * n), ovr.ket('0' * n), ovr.ket('1' * n)))]:
        U, V = twb.frame_np(*f, n, 2); P, DU, DV = twb.fast(U, V, n)
        Q, sU, sV = [x.numpy() for x in ovr.law_t(U, V, n)]
        row = []
        for t in [0.5, 2 / 3, 1.0]:
            F = sum(t ** (len(S) - 1) * ovr.gval(P[S].numpy()) for S in twb.nonempty(n))
            row.append(f't={t:.3f}: F+2B={F + 2 * ovr.Bt(sU, sV, n, t):+.2e}')
        print(f'[A6]  n={n} {nm:8s} ' + '  '.join(row))

# equality manifold (A7): single-excitation anchored frames u = (|0^n>, u1), v = (|0^n>, v1), u1 = sum_{j,a} c_{j,a}|a at j>,
# v1 = sum_{j,a} mu_j c_{j,a}|a at j>  (site-j amplitude vectors parallel; mu_j arbitrary complex): CGSL_tw is an EQUALITY
# at every t; AH_tw slack = 2t( sum_j ||c_j|| ||d_j|| - |<v1|u1>| ).
wc = 0; wa = 0
for n, d in [(3, 2), (4, 2), (6, 2), (3, 3), (4, 3)]:
    for trial in range(4):
        D = d ** n; u1 = np.zeros(D, complex); v1 = np.zeros(D, complex)
        for j in range(n):
            mu = rng.standard_normal() + 1j * rng.standard_normal()
            for a in range(1, d):
                x = [0] * n; x[j] = a; i = np.ravel_multi_index(x, (d,) * n)
                u1[i] = rng.standard_normal() + 1j * rng.standard_normal(); v1[i] = mu * u1[i]
        u1 /= np.linalg.norm(u1); v1 /= np.linalg.norm(v1); e0 = np.zeros(D, complex); e0[0] = 1
        U, V = twb.frame_np(e0, u1, e0, v1, n, d); P, DU, DV = twb.fast(U, V, n)
        Q, sU, sV = [x.numpy() for x in ovr.law_t(U, V, n)]
        cn = [np.linalg.norm([u1[np.ravel_multi_index([a if k == j else 0 for k in range(n)], (d,) * n)] for a in range(1, d)]) for j in range(n)]
        dn = [np.linalg.norm([v1[np.ravel_multi_index([a if k == j else 0 for k in range(n)], (d,) * n)] for a in range(1, d)]) for j in range(n)]
        for t in [0.3, 2 / 3, 0.9]:
            B = ovr.Bt(sU, sV, n, t)
            F = sum(t ** (len(S) - 1) * ovr.gval(P[S].numpy()) for S in twb.nonempty(n))
            wc = max(wc, abs(F + 2 * B))
            gA = ovr.gval(ovr.Aop(Q, n, t))
            wa = max(wa, abs((gA + 2 * t * B) - 2 * t * (np.dot(cn, dn) - abs(np.vdot(v1, u1)))))
print(f'[A7]  single-excitation anchored frames with parallel site amplitudes (d=2,3): max |F + 2B_t| = {wc:.1e} (CGSL_tw equality);'
      f' max |AH slack - 2t(sum_j |c_j||d_j| - |<v1|u1>|)| = {wa:.1e}')
