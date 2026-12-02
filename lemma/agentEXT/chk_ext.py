"""agentEXT: checks of every PROVED identity / inequality in PROOF.md.  Tags [..] are cited in PROOF.md.
run:  cd lemma/agentEXT && python3 -I chk_ext.py > chk_ext.out      (a few minutes)"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ext import *
rng = np.random.default_rng(2026)
t = T23; lam = 1 + 2 * t
def say(tag, msg): print(f'[{tag}] {msg}', flush=True)
def g1(m): return 0.0 if m == 0 else t + (-t) ** m
def h(m): return (1 + t) ** m + (-t) ** m - 1

def rand_vec(D): v = rng.standard_normal(D) + 1j * rng.standard_normal(D); return v / np.linalg.norm(v)
def rand_unitary(d): q, _ = np.linalg.qr(rng.standard_normal((d, d)) + 1j * rng.standard_normal((d, d))); return q
def kronall(ms):
    out = ms[0]
    for m in ms[1:]: out = np.kron(out, m)
    return out
def Wop(X, n, d, om):
    """operator W(X) = sum_R om_R X_R (x) 1_{R^c}  (so that Phi(X, Y) = Tr[W(X) Y])."""
    D = d ** n; out = np.zeros((D, D), complex)
    for R in range(1 << n):
        keep = [j for j in range(n) if R >> j & 1]; rest = [j for j in range(n) if not R >> j & 1]
        out += om[R] * embed_R(partial_trace(X, rest, n, d), keep, n, d)
    return out
def partial_trace(X, rest, n, d):
    keep = [j for j in range(n) if j not in rest]
    T = X.reshape((d,) * (2 * n))
    perm = keep + rest + [n + j for j in keep] + [n + j for j in rest]
    T = T.transpose(perm).reshape(d ** len(keep), d ** len(rest), d ** len(keep), d ** len(rest))
    return np.einsum('aibi->ab', T)
def embed_R(XR, keep, n, d):
    rest = [j for j in range(n) if j not in keep]
    big = np.kron(XR, np.eye(d ** len(rest)))      # order (keep, rest)
    perm = keep + rest
    inv = np.argsort(perm)
    T = big.reshape((d,) * (2 * n)).transpose(list(inv) + [n + i for i in inv])
    return T.reshape(d ** n, d ** n)
def Phi(X, Y, n, d, om):
    return np.trace(Wop(X, n, d, om) @ Y)
def S_of(u, n, d, om):
    return Phi(np.outer(u, u.conj()), np.outer(u, u.conj()), n, d, om).real
def Ex(idx, n, d):
    """excitation set of basis index (product basis, |0> = reference)."""
    digs = np.unravel_index(idx, (d,) * n); return [j for j in range(n) if digs[j] != 0], digs

# ---------------------------------------------------------------- [W1]
err = 0
for n in range(1, 7):
    err = max(err, np.max(abs(om_c1(n) - om_c(n, c1))),
              np.max(abs(om_hat(n) - om_c(n, lambda k: lam ** k - 1))))
say('W1', f'sum_T c1 Pi_T = (x)(-t+(1+t)F) - (1+t)F_[n] + t, and Ahat weights: max err {err:.1e} (n=1..6)')

# ---------------------------------------------------------------- [THIN] W_pi diagonal, eigenvalues g(|E|) >= 0
worst = 0; mineig = 9
for n, d in [(3, 2), (4, 2), (3, 3)]:
    om = om_c1(n); Us = [rand_unitary(d) for _ in range(n)]; Ub = kronall(Us)
    pi = Ub[:, 0]
    W = Wop(np.outer(pi, pi.conj()), n, d, om)
    Wb = Ub.conj().T @ W @ Ub
    diag = np.array([g1(len(Ex(i, n, d)[0])) for i in range(d ** n)])
    worst = max(worst, np.max(abs(Wb - np.diag(diag))))
    mineig = min(mineig, np.linalg.eigvalsh(W).min())
say('THIN', f'W(pi pi^+) = diag g(|E(x)|) in the pi-adapted product basis: max err {worst:.1e}; min eigenvalue {mineig:+.2e} (>= 0)')

# ---------------------------------------------------------------- [GROW] exact quartic expansion and s(a)
worst = 0; worst_s = 0; smin = 9
for n, d in [(3, 2), (4, 2), (3, 3)]:
    om = om_c1(n); Ub = kronall([rand_unitary(d) for _ in range(n)]); pi = Ub[:, 0]
    for trial in range(3):
        coef = np.zeros(d ** n, complex)
        for i in range(d ** n):
            if len(Ex(i, n, d)[0]) >= 2: coef[i] = rng.standard_normal() + 1j * rng.standard_normal()
        coef /= np.linalg.norm(coef); a = Ub @ coef
        s_formula = 2 * sum(abs(coef[i]) ** 2 * h(len(Ex(i, n, d)[0])) for i in range(d ** n))
        P, A_ = np.outer(pi, pi.conj()), np.outer(a, a.conj())
        s_direct = (Phi(np.outer(pi, a.conj()) + np.outer(a, pi.conj()), np.outer(pi, a.conj()) + np.outer(a, pi.conj()), n, d, om)
                    + 2 * Phi(P, A_, n, d, om)).real
        worst_s = max(worst_s, abs(s_formula - s_direct)); smin = min(smin, s_formula)
        c3 = 4 * Phi(np.outer(pi, a.conj()), A_, n, d, om).real; c4 = S_of(a, n, d, om)
        for eps in [0.3, 0.05]:
            c = np.sqrt(1 - eps ** 2); u = c * pi + eps * a
            worst = max(worst, abs(S_of(u, n, d, om) - (c ** 2 * eps ** 2 * s_formula + c * eps ** 3 * c3 + eps ** 4 * c4)))
say('GROW', f'S(c pi + eps a) = c^2 eps^2 s(a) + 4c eps^3 Re Phi(pi a^+, aa^+) + eps^4 S(a) (a in V>=2(pi)): max err {worst:.1e}; '
            f's(a) = 2 sum |a_x|^2 h(|E(x)|): err {worst_s:.1e}; min s(a) over tests {smin:.4f} >= 40/9 = {40/9:.4f}')
say('GROW', 'h(m) = (1+t)^m + (-t)^m - 1 for m = 2..12: ' + ' '.join(f'{h(m):.4f}' for m in range(2, 13)) + '  (min = h(2) = 20/9)')
say('GROW', 'g(m) = t + (-t)^m for m = 2..12: ' + ' '.join(f'{g1(m):.4f}' for m in range(2, 13)) + '  (min over m>=2 = g(3) = 10/27)')

# ---------------------------------------------------------------- [V1] W_w pi = kappa pi for w in V1(pi)
worst = 0
for n, d in [(3, 2), (4, 2), (3, 3)]:
    om = om_c1(n); Ub = kronall([rand_unitary(d) for _ in range(n)]); pi = Ub[:, 0]
    coef = np.zeros(d ** n, complex)
    for i in range(d ** n):
        if len(Ex(i, n, d)[0]) == 1: coef[i] = rng.standard_normal() + 1j * rng.standard_normal()
    coef /= np.linalg.norm(coef); w = Ub @ coef
    v = Wop(np.outer(w, w.conj()), n, d, om) @ pi
    kappa = np.vdot(pi, v); worst = max(worst, np.linalg.norm(v - kappa * pi))
say('V1', f'W(ww^+) pi = kappa pi for every w in V1(pi) (single excitations): max residual {worst:.1e}')

# ---------------------------------------------------------------- [ONE] one-site pair second-order forms
worst = 0; ratio_max = -9; eqgap = 9
for n, d in [(3, 2), (4, 2), (3, 3)]:
    om = om_c1(n); Ub = kronall([rand_unitary(d) for _ in range(n)])
    pi = Ub[:, 0]; idx1 = np.ravel_multi_index(tuple([1] + [0] * (n - 1)), (d,) * n); pi1 = Ub[:, idx1]
    def Vge2(ref_digits_fn):
        return [i for i in range(d ** n) if ref_digits_fn(i) >= 2]
    E0 = lambda i: len(Ex(i, n, d)[0])
    def E1(i):
        digs = np.unravel_index(i, (d,) * n); ref = [1] + [0] * (n - 1)
        return sum(1 for j in range(n) if digs[j] != ref[j])
    Ia = [i for i in range(d ** n) if E0(i) >= 2]; Ib = [i for i in range(d ** n) if E1(i) >= 2]
    W0 = Wop(np.outer(pi, pi.conj()), n, d, om); W1 = Wop(np.outer(pi1, pi1.conj()), n, d, om)
    for trial in range(4):
        ca = np.zeros(d ** n, complex); cb = np.zeros(d ** n, complex)
        ca[Ia] = rng.standard_normal(len(Ia)) + 1j * rng.standard_normal(len(Ia))
        cb[Ib] = rng.standard_normal(len(Ib)) + 1j * rng.standard_normal(len(Ib))
        ca /= np.linalg.norm(ca); cb /= np.linalg.norm(cb); a = Ub @ ca; b = Ub @ cb
        Xd = Phi(np.outer(pi, a.conj()) + np.outer(a, pi.conj()), np.outer(pi1, b.conj()) + np.outer(b, pi1.conj()), n, d, om).real
        Xf = 0
        for i in Ia:
            digs = list(np.unravel_index(i, (d,) * n))
            if digs[0] == 0:
                j = np.ravel_multi_index(tuple([1] + digs[1:]), (d,) * n)
                Xf += -2 * t * (1 + t) ** E0(i) * (np.conj(ca[i]) * cb[j]).real
        Ad = np.vdot(a, W1 @ a).real; Af = sum(abs(ca[i]) ** 2 * g1(E1(i)) for i in range(d ** n))
        Bd = np.vdot(b, W0 @ b).real; Bf = sum(abs(cb[i]) ** 2 * g1(E0(i)) for i in range(d ** n))
        worst = max(worst, abs(Xd - Xf), abs(Ad - Af), abs(Bd - Bf))
    # leading-order lemma: sup_{a,b} (-X - 2 sqrt(AB)) / sqrt(s(a)s(b)) = t ; maximise numerically over a, b
    from scipy.optimize import minimize
    sa = np.array([2 * h(E0(i)) for i in range(d ** n)]); sb = np.array([2 * h(E1(i)) for i in range(d ** n)])
    ga = np.array([g1(E1(i)) for i in range(d ** n)]); gb = np.array([g1(E0(i)) for i in range(d ** n)])
    pairs = [(i, np.ravel_multi_index(tuple([1] + list(np.unravel_index(i, (d,) * n))[1:]), (d,) * n))
             for i in Ia if np.unravel_index(i, (d,) * n)[0] == 0]
    def F(p):
        ca = np.zeros(d ** n, complex); cb = np.zeros(d ** n, complex)
        ca[Ia] = p[:len(Ia)] + 1j * p[len(Ia):2 * len(Ia)]; o = 2 * len(Ia)
        cb[Ib] = p[o:o + len(Ib)] + 1j * p[o + len(Ib):]
        X = sum(-2 * t * (1 + t) ** E0(i) * (np.conj(ca[i]) * cb[j]).real for i, j in pairs)
        A = np.sum(abs(ca) ** 2 * ga); B = np.sum(abs(cb) ** 2 * gb)
        s1 = np.sum(abs(ca) ** 2 * sa); s2 = np.sum(abs(cb) ** 2 * sb)
        return -(-X - 2 * np.sqrt(A * B)) / np.sqrt(s1 * s2)
    best = -9
    for st in range(6):
        res = minimize(F, rng.standard_normal(2 * len(Ia) + 2 * len(Ib)), method='BFGS')
        best = max(best, -res.fun)
    ratio_max = max(ratio_max, best)
    # spectator data: a = |0>_1 (x) chi, b = |1>_1 (x) chi with chi in V>=2 on the rest -> ratio exactly t
    chi = np.zeros(d ** n, complex); i2 = np.ravel_multi_index(tuple([0] + [1] * (n - 1)), (d,) * n)
    j2 = np.ravel_multi_index(tuple([1] + [1] * (n - 1)), (d,) * n)
    p = np.zeros(2 * len(Ia) + 2 * len(Ib)); p[Ia.index(i2)] = 1; p[2 * len(Ia) + Ib.index(j2)] = 1
    eqgap = min(eqgap, abs(-F(p) - t))
say('ONE', f'one-site pair forms X(a,b) = -2t Re sum_(x1=0) (1+t)^|E(x)| conj(a_x) b_(x+e1), A(a) = <a|W_pi1|a>, B(b) = <b|W_pi|b>: max err {worst:.1e}')
say('ONE', f'leading-order lemma: numerical sup of (-X - 2 sqrt(AB))/sqrt(s(a)s(b)) = {ratio_max:.10f} (t = {t:.10f}); '
           f'spectator data attains t: |ratio - t| = {eqgap:.1e}')

# ---------------------------------------------------------------- [SPEC1] one-site core (x) spectator frames have r = t exactly
worst = 0
for n, d in [(3, 2), (4, 2), (3, 3), (5, 2)]:
    phi = rand_vec(d ** (n - 1))
    e0 = np.zeros(d); e0[0] = 1; e1 = np.zeros(d); e1[1] = 1
    U = torch.tensor(np.stack([np.kron(e0, phi), np.kron(e1, phi)]))
    S, S2, Q = SSQ(U, n, d, om_c1(n)); worst = max(worst, abs((-Q / torch.sqrt(S * S2)).item() - t))
say('SPEC1', f'r = t exactly on (one-site core) (x) (arbitrary spectator) frames: max |r - t| = {worst:.1e}')

# ---------------------------------------------------------------- [CLAIMF] first-order terms near one-site pairs
mx = 0
for n, d in [(3, 2), (4, 2), (3, 3)]:
    om = om_c1(n)
    for scale in [1e-1, 1e-2, 1e-3]:
        for trial in range(4):
            Us = [rand_unitary(d) for _ in range(n)]
            pis = [U_[:, 0] for U_ in Us]
            pps = [Us[0][:, 1] * np.sqrt(1 - scale ** 2) + scale * rand_vec(d) * 0.5] + \
                  [Us[j][:, 0] + scale * rand_vec(d) for j in range(1, n)]
            pps = [p / np.linalg.norm(p) for p in pps]
            pi, pp = kronall([p[:, None] for p in pis])[:, 0], kronall([p[:, None] for p in pps])[:, 0]
            c = [np.vdot(pps[j], pis[j]) for j in range(n)]
            eta = np.sqrt(sum(1 - abs(c[j]) ** 2 for j in range(1, n)))
            Ub = kronall(Us)
            coef = np.zeros(d ** n, complex)
            for i in range(d ** n):
                if len(Ex(i, n, d)[0]) >= 2: coef[i] = rng.standard_normal() + 1j * rng.standard_normal()
            coef /= np.linalg.norm(coef); a = Ub @ coef
            val = abs(np.vdot(a, Wop(np.outer(pp, pp.conj()), n, d, om) @ pi))
            Qpp = np.vdot(pi, Wop(np.outer(pp, pp.conj()), n, d, om) @ pi).real
            mx = max(mx, val / (abs(c[0]) * eta + eta ** 2))
            if Qpp < 0.05 * g1(2) * (3 / 4) * 4.0 ** (-(n - 2)) * eta ** 2: mx = np.inf
say('CLAIMF', f'|<a|W_pi\'|pi>| / (|c_1| eta + eta^2) <= {mx:.3f} over scales 1e-1..1e-3 (bounded, as in Lemma 1.5); Q(pi,pi\') >= k eta^2 held')

# ---------------------------------------------------------------- [SC] symmetric criticality
def grad_r(U, n, d):
    D = d ** n; x = torch.tensor(np.concatenate([U.T.real.reshape(-1), U.T.imag.reshape(-1)]), requires_grad=True)
    S, S2, Q = SSQ_fast(frame_from(x, D), n, d, om_c1(n)); v = -Q / torch.sqrt(S * S2)
    g, = torch.autograd.grad(v, x); return v.item(), g.norm().item()
def dicke(n, k):
    v = np.zeros(2 ** n, complex)
    for S_ in itertools.combinations(range(n), k): v[sum(1 << (n - 1 - j) for j in S_)] = 1
    return v / np.linalg.norm(v)
gm = 0; out = []
for n in range(3, 7):
    for m in range(2, n + 1):
        v, gn = grad_r(ghz_frame(m, n), n, 2); gm = max(gm, gn)
        Ul = [lu for lu in [rand_unitary(2) for _ in range(n)]]
        v2, gn2 = grad_r((kronall(Ul) @ ghz_frame(m, n).T).T, n, 2); gm = max(gm, gn2)
    for k in range(1, n):
        for l in range(k + 1, n):
            v, gn = grad_r(np.stack([dicke(n, k), dicke(n, l)]), n, 2); gm = max(gm, gn)
for m in range(2, 4):
    v, gn = grad_r(ghz_frame(m, 3, 3), 3, 3); gm = max(gm, gn)
say('SC', f'|grad r| at GHZ_m (x) product (n=3..6, also LU-rotated; d=3 embeddings) and at all Dicke pairs (D_k,D_l) n=3..6: max {gm:.1e}')
say('SC', 'exact values: r(GHZ_3) = 7/9: ' + f'{grad_r(ghz_frame(3, 3), 3, 2)[0]:.12f}' +
    f';  r(D1,D2; n=3) = 3/4: {grad_r(np.stack([dicke(3, 1), dicke(3, 2)]), 3, 2)[0]:.12f}' +
    f';  r(D2,D3; n=5) = 22/27: {grad_r(np.stack([dicke(5, 2), dicke(5, 3)]), 5, 2)[0]:.12f} ({22/27:.12f})')
U = torch.tensor(np.stack([dicke(3, 1), dicke(3, 2)])); S, S2, Q = SSQ(U, 3, 2, om_c1(3))
say('SC', f'(W_3, Wbar_3): S = S\' = {S.item():.12f} (40/27 = {40/27:.12f}), Q = {Q.item():.12f} (-10/9)')
po = product_overlap(U, 3, 2, rng); eps, _ = eps_plane(U, 3, 2)
say('SC', f'(W_3, Wbar_3) plane: max_pi ||P pi||^2 = {po:.12f} (3/4: no product vector), eps = {eps:.6f}; spectator impurities min = '
          f'{min(spectator_profile(U, 3, 2).values()):.4f} (> 0: no spectator)')

# ---------------------------------------------------------------- [ORB] qubit-site orbit formula and relative invariance of Delta_j
def phi1_C(C, n, d):
    return Phi(C, C, n, d, om_c1(n)).real
def trj(C, j, n, d, Hm=None):
    """Tr_j[(H (x) 1) C]  (site j), result on the other n-1 sites (in order)."""
    T = C.reshape((d,) * (2 * n))
    if Hm is None: Hm = np.eye(d)
    T = np.tensordot(Hm, T, axes=([0, 1], [n + j, j]))   # sum_ab H_ba C_(a..),(b..) : contract H[b,a] with C[a(row j), b(col j)]
    return T.reshape(d ** (n - 1), d ** (n - 1))
worst = 0; worst_inv = 0
for n in [3, 4]:
    d = 2
    X = rng.standard_normal((d ** n, 2)) + 1j * rng.standard_normal((d ** n, 2)); C = X @ X.conj().T
    for j in range(n):
        Delta = phi1_C(C, n, d) - phi1_C(trj(C, j, n, d), n - 1, d)
        for trial in range(3):
            g = rng.standard_normal((2, 2)) + 1j * rng.standard_normal((2, 2))
            G = kronall([g if k == j else np.eye(2) for k in range(n)])
            Cg = G @ C @ G.conj().T; Hm = g.conj().T @ g
            lhs = phi1_C(Cg, n, d)
            rhs = phi1_C(trj(C, j, n, d, Hm), n - 1, d) + np.linalg.det(Hm).real * Delta
            worst = max(worst, abs(lhs - rhs) / max(1, abs(lhs)))
            Dg = phi1_C(Cg, n, d) - phi1_C(trj(Cg, j, n, d), n - 1, d)
            worst_inv = max(worst_inv, abs(Dg - abs(np.linalg.det(g)) ** 2 * Delta) / max(1, abs(Dg)))
say('ORB', f'qubit site j: Phi1(gCg^+) = Phi1_(n-1)(Tr_j[(H(x)1)C]) + det(H) Delta_j(C), H = g^+g: max rel err {worst:.1e}; '
           f'Delta_j(gCg^+) = |det g|^2 Delta_j(C): max rel err {worst_inv:.1e}')

# ---------------------------------------------------------------- [AFORM] qubit a-form
sy = np.array([[0, -1j], [1j, 0]])
worst = 0
for n in [2, 3, 4, 5]:
    X = rng.standard_normal((2 ** n, 2)) + 1j * rng.standard_normal((2 ** n, 2)); C = X @ X.conj().T
    tot = 0
    for Sm in range(1 << n):
        Sset = [j for j in range(n) if Sm >> j & 1]
        if len(Sset) < 2: continue
        rest = [j for j in range(n) if j not in Sset]
        CS = partial_trace(C, rest, n, 2)
        J = kronall([sy] * len(Sset)); Ct = J @ CS.conj() @ J
        tot += (-1) ** len(Sset) * ((1 + t) ** len(Sset) - 1 - t) * np.trace(CS @ Ct).real
    worst = max(worst, abs(tot - phi1_C(C, n, 2)) / abs(tot))
say('AFORM', f'qubits: Phi1(C) = sum_(|S|>=2) (-1)^|S| ((1+t)^|S| - 1 - t) Tr(C_S Ctilde_S): max rel err {worst:.1e} (n=2..5)')
print('done')
