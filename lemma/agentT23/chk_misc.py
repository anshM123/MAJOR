"""Checks: Prop 2 (two-site core (x) one-site spectator), Bloch formulas for D^j, D^ABC (d=2),
u=v uniform-phase reduction to the star inequality, GHZ_n exact values, concavity sign g_123<=0 at d=2."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, itertools
from lib import *
rng = np.random.default_rng(11)
def rc(*s): return rng.standard_normal(s) + 1j * rng.standard_normal(s)
def unit(x): return x / np.linalg.norm(x)
def onb2(D):
    Q, _ = np.linalg.qr(rc(D, 2)); return [Q[:, 0], Q[:, 1]]
# ---- Prop 2
w = {'ident': 0.0, 'budget': 0.0, 'final': 9.0}
for trial in range(20):
    d = 2 if trial < 12 else 3; t = rng.uniform(0, 1)
    x = onb2(d * d); y = onb2(d * d); ph = unit(rc(d)); ch = unit(rc(d))
    U = [np.kron(x[k], ph) for k in range(2)]; V = [np.kron(y[k], ch) for k in range(2)]
    g = sectors_np(U, V, 3, d); gc = sectors_np(x, y, 2, d)
    cC = 1 - abs(np.vdot(ph, ch)) ** 2
    core = sum(t ** (len(S) - 1) * gc[S] for S in gc)
    full = sum(t ** (len(S) - 1) * g[S] for S in g)
    w['ident'] = max(w['ident'], abs(full - ((1 + t * cC) * core + 2 * cC)))
    BK, _ = budgets_np(U, V, 3, d); BKc, _ = budgets_np(x, y, 2, d)
    Bs = sum(BK[(j,)] for j in range(3)); Bc = BKc[(0,)] + BKc[(1,)]
    w['budget'] = max(w['budget'], abs(Bs - Bc), BK[(0, 1, 2)])
    w['final'] = min(w['final'], full + 2 * Bs)
    if core + 2 * Bc < -1e-7: print('CGSL2 sitewise violated?!', core + 2 * Bc)
print('Prop2:', w, '(ident, budget ~0; final >= 0)')
# ---- Bloch formulas (d=2), random 4-qubit psi with rho_L = I/2 (i.e. orthonormal frame)
P = [np.eye(2), np.array([[0, 1], [1, 0]]), np.array([[0, -1j], [1j, 0]]), np.diag([1., -1.])]
def expv(psi, ops_):   # ops_: dict site->pauli index, sites 0..3 (3 = L)
    M = np.array([[1.0]])
    for s in range(4): M = np.kron(M, P[ops_.get(s, 0)])
    return np.real(np.vdot(psi, M @ psi))
err = 0
for trial in range(10):
    Uf = onb2(8); psi = (np.kron(Uf[0], [1, 0]) + np.kron(Uf[1], [0, 1])) / np.sqrt(2)
    a = [sum(expv(psi, {j: i}) ** 2 for i in (1, 2, 3)) for j in range(3)]
    tau = [sum(expv(psi, {j: i, 3: k}) ** 2 for i in (1, 2, 3) for k in (1, 2, 3)) for j in range(3)]
    Dc = Dcomp_np(Uf[0], Uf[1], 3, 2)
    for j in range(3):
        k, l = [i for i in range(3) if i != j]
        err = max(err, abs(Dc[(j,)] - (3 - a[j] + a[k] + a[l] + tau[j] - tau[k] - tau[l]) / 8))
    err = max(err, abs(Dc[(0, 1, 2)] - (sum(tau) - sum(a) - 1) / 8))
print('Bloch D formulas max err', err)
# ---- u=v uniform phase: sum_S t^{|S|-1} ell_S(C) + 2 sum_j Tr[Pi_j CC] + 2c Tr[Pi_ABC CC] = (4+4t)[sum p_jk - kappa p_123]
O = ops(3, 2); err = 0; mn = 9
for trial in range(200):
    Uf = onb2(8); al, be = rng.uniform(0.1, 2, 2)
    C = al * np.outer(Uf[0], Uf[0].conj()) + be * np.outer(Uf[1], Uf[1].conj()); CC = np.kron(C, C)
    t = rng.uniform(0, 1); c = 4 * t - 3
    lhs = sum(t ** (len(S) - 1) * np.real(np.trace(O['L'][S] @ np.kron(*[np.eye(1)]*0) if False else O['L'][S] @ (O['F'][0] @ O['F'][1] @ O['F'][2]) @ CC)) for S in nonempty(3))
    p = {T: np.real(np.trace(O['Pi'][T] @ CC)) for T in subsets(3)}
    tot = lhs + 2 * sum(p[(j,)] for j in range(3)) + 2 * c * p[(0, 1, 2)]
    kap = (3 + t + 2 * t * t) / (1 + t)
    err = max(err, abs(tot - (4 + 4 * t) * (sum(p[T] for T in p if len(T) == 2) - kap * p[(0, 1, 2)])))
    # star form: sum p_jk - 3 p_123 = (Tr C)^2 (3 - sum_j ||T_jL||^2)/8 for this C  (normalised purification)
    mn = min(mn, sum(p[T] for T in p if len(T) == 2) - 3 * p[(0, 1, 2)])
print('u=v uniform-phase identity err', err, ' min(sum p_jk - 3 p_123) =', mn, '(>=0 by star)')
# ---- GHZ_n exact: sum = -2 t^{n-1}, sitewise budget n 2^{1-n}
for n in [3, 4]:
    U = [ket('0' * n), ket('1' * n)]; g = sectors_np(U, U, n, 2); BK, _ = budgets_np(U, U, n, 2)
    t = 2 / 3; s = sum(t ** (len(S) - 1) * g[S] for S in g)
    print(f'GHZ_{n}: sum {s:.6f} vs -2t^(n-1) {-2*t**(n-1):.6f}; sitewise {sum(BK[(j,)] for j in range(n)):.6f} vs n2^(1-n) {n*2**(1-n):.6f}')
for n in range(3, 12):
    print(f'  n={n}: GHZ_n sitewise slack at t=2/3: {n*2**(1-n) - (2/3)**(n-1):+.5f}   threshold t_n = n^(1/(n-1))/2 = {n**(1/(n-1))/2:.4f}')
# ---- d=2 top sector sign
mx = -9
for trial in range(200):
    U = onb2(8); V = onb2(8); P3 = Pmats_np(U, V, 3, 2)[(0, 1, 2)]; mx = max(mx, gval(P3))
print('max g_123 at d=2 over random frames:', mx, '(<= 0)')
# ---- star identity: sum p_jk - 3 p_123 = (Tr C)^2 (3 - sum_j ||T_jL||^2)/8, purification psi = sum_k sqrt(c_k) u_k |k>_L (normalised)
err = 0; mx = 0
for trial in range(50):
    Uf = onb2(8); c = rng.uniform(0.05, 1, 2); c = c / c.sum()
    C = sum(c[k] * np.outer(Uf[k], Uf[k].conj()) for k in range(2)); CC = np.kron(C, C)
    p = {T: np.real(np.trace(O['Pi'][T] @ CC)) for T in subsets(3)}
    psi = sum(np.sqrt(c[k]) * np.kron(Uf[k], np.eye(2)[k]) for k in range(2))
    tau = [sum(expv(psi, {j: i, 3: k}) ** 2 for i in (1, 2, 3) for k in (1, 2, 3)) for j in range(3)]
    err = max(err, abs(sum(p[T] for T in p if len(T) == 2) - 3 * p[(0, 1, 2)] - (3 - sum(tau)) / 8)); mx = max(mx, sum(tau))
print('star identity err', err, ' max sum ||T_jL||^2 over samples', mx, '(<=3, star)')
# ---- Identity 6 (d=2): F(t)+2B(t) = (1-t)Exc1 + t Exc3 + 2t(1-t)|det N| - 2t CSgap
err = 0
for trial in range(30):
    U = onb2(8); V = onb2(8); t = rng.uniform(0, 1)
    g = sectors_np(U, V, 3, 2); BK, DD = budgets_np(U, V, 3, 2)
    B1 = sum(BK[(j,)] for j in range(3)); B3 = BK[(0, 1, 2)]
    F = sum(t ** (len(S) - 1) * g[S] for S in g); Bt = B1 + (4 * t - 3) * B3
    E = np.kron(np.kron(np.array([[0, 1], [-1, 0]]), np.array([[0, 1], [-1, 0]])), np.array([[0, 1], [-1, 0]]))
    N = np.array([[U[k] @ E @ V[l] for l in range(2)] for k in range(2)]); dN = abs(np.linalg.det(N))
    ex1 = sum(g[(j,)] for j in range(3)) + 2 * B1 - 6 * B3; ex3 = sum(g.values()) + 2 * DD
    gap = DD - sum(BK.values())
    err = max(err, abs(F + 2 * Bt - ((1 - t) * ex1 + t * ex3 + 2 * t * (1 - t) * dN - 2 * t * gap)), abs(g[(0, 1, 2)] + 2 * dN))
print('Identity 6 max err (incl. g123 = -2|det N|):', err)
