"""Task 2: the exact cone identity  F_L (x) W_i  in  cone{(A(x)B)^dag F_L' (A(x)B)} + PSD  on (C^2 (x) C^3)^{(x)2}.
(1) verify the crossed-picture formula q_n(C) = Tr[(F_L (x) W^{(x)n}) (rho_Y (x) sigma_Z)], rho_Y = |y~><y~|, y~ = sum_k e_k (x) y_k
(2) verify piece functionals: Tr[X_N]=|N|^2, Tr[(F_L(x)I)X_N]=|Tr_L N|^2, Tr[(I(x)F_i)X_N]=|Tr_i N|^2, Tr[F_6 X_N]=|Tr N|^2
(3) sector LP (after U(2)xU(3) twirl): max lambda s.t. sum_a w_a p(N_a) + r = T_vec, r >= lambda*dims."""
import sys, itertools, numpy as np, torch
sys.path.insert(0, '/home/user/MAJOR/lemma/agentGS')
from remlib import q, from_YZ, rand_YZ
from scipy.optimize import linprog
rng = np.random.default_rng(0); s = 0.4
def swap(d):
    F = np.zeros((d * d, d * d))
    for a in range(d):
        for b in range(d): F[a * d + b, b * d + a] = 1
    return F
# (1) n = 2: ordering of the big space: (L, i1, i2)_row (x) (L, i1, i2)_col
n = 2; Y, Z = rand_YZ(n, rng); C = from_YZ(Y, Z)
yt = Y.numpy().T.reshape(-1); zt = Z.numpy().T.reshape(-1)   # index (k, x) k-major
rho = np.outer(yt, yt.conj()); sig = np.outer(zt, zt.conj())
D = 2 * 3 ** n
def op_on(parts):  # parts: list of (d, op on d*d [row,col]) for L, site1, site2 -> operator on (row)(col)
    ds = [p[0] for p in parts]; M = np.ones((1, 1))
    T = np.ones([1] * 0)
    full = np.zeros((D * D, D * D))
    # build via tensor reshuffle: op_k acts on (row_k, col_k); big op = permuted kron
    K = parts[0][1]
    for p in parts[1:]: K = np.kron(K, p[1])
    m = len(ds)
    K = K.reshape(*[x for d in ds for x in (d, d)], *[x for d in ds for x in (d, d)])  # (r1 c1 r2 c2 ...)(r1' c1' ...)
    perm_in = [2 * j for j in range(m)] + [2 * j + 1 for j in range(m)]
    perm = perm_in + [2 * m + x for x in perm_in]
    return K.transpose(perm).reshape(D * D, D * D)
W = np.eye(9) - s * swap(3)
Tfull = op_on([(2, swap(2)), (3, W), (3, W)])
val = np.trace(Tfull @ np.kron(rho, sig)).real
print('(1) crossed formula: q =', q(C, n, s).item(), ' Tr[(F_L x W x W)(rho x sig)] =', val)
# (2) piece functionals on L(x)i (6-dim): X_N = sum_mm' |a_m><a_m'| (x) |b_m'><b_m|, N = sum a_m b_m^dag
a = rng.standard_normal((2, 6)) + 1j * rng.standard_normal((2, 6)); b = rng.standard_normal((2, 6)) + 1j * rng.standard_normal((2, 6))
X = sum(np.kron(np.outer(a[m], a[mp].conj()), np.outer(b[mp], b[m].conj())) for m in range(2) for mp in range(2))
N = sum(np.outer(a[m], b[m].conj()) for m in range(2))
FL = np.kron(np.kron(swap(2).reshape(2, 2, 2, 2).transpose(0, 2, 1, 3).reshape(4, 4), np.eye(9)).reshape(2, 2, 3, 3, 2, 2, 3, 3).transpose(0, 2, 1, 3, 4, 6, 5, 7).reshape(36, 36) * 0, np.eye(1)) if False else None
def lift(opL, opi):  # opL on (L_r L_c), opi on (i_r i_c) -> op on (L_r i_r)(L_c i_c)
    K = np.kron(opL, opi).reshape(2, 2, 3, 3, 2, 2, 3, 3)  # (Lr Lc ir ic)(Lr' Lc' ir' ic')
    return K.transpose(0, 2, 1, 3, 4, 6, 5, 7).reshape(36, 36)
F2, F3 = swap(2), swap(3)
N4 = N.reshape(2, 3, 2, 3)
trL = np.einsum('kakb->ab', N4); tri = np.einsum('kala->kl', N4)
print('(2) TrX', np.trace(X).real, np.linalg.norm(N) ** 2, '| F_L:', np.trace(lift(F2, np.eye(9)) @ X).real, np.linalg.norm(trL) ** 2,
      '| F_i:', np.trace(lift(np.eye(4), F3) @ X).real, np.linalg.norm(tri) ** 2, '| F6:', np.trace(lift(F2, F3) @ X).real, abs(np.trace(N)) ** 2)
T36 = lift(F2, W)
print('    T = F_L(x)W_i: Hermitian', np.allclose(T36, T36.conj().T), ' eigs', np.round(np.unique(np.round(np.linalg.eigvalsh(T36), 8)), 4))
# (3) sector LP.  sectors (eL,ei) in (++,+-,-+,--); dims 18,9,6,3; T_vec = trace of T in each sector
dims = np.array([18, 9, 6, 3.]); Tv = np.array([18 * (1 - s), 9 * (1 + s), -6 * (1 - s), -3 * (1 + s)])
P = [lift((np.eye(4) + e1 * F2) / 2, (np.eye(9) + e2 * F3) / 2) for e1, e2 in [(1, 1), (1, -1), (-1, 1), (-1, -1)]]
print('    sector traces of T (direct):', [round(np.trace(Pk @ T36).real, 6) for Pk in P], ' formula:', Tv)
def pvec(N):
    N4 = N.reshape(2, 3, 2, 3); n0 = np.linalg.norm(N) ** 2; nL = np.linalg.norm(np.einsum('kakb->ab', N4)) ** 2
    ni = np.linalg.norm(np.einsum('kalb->kl', N4.transpose(0, 1, 2, 3)) if False else np.einsum('kala->kl', N4)) ** 2; n6 = abs(np.trace(N)) ** 2
    return np.array([n0 + nL + ni + n6, n0 + nL - ni - n6, n0 - nL + ni - n6, n0 - nL - ni + n6]) / 4
print('    p(N) direct vs formula:', np.round([np.trace(Pk @ X).real for Pk in P], 6), np.round(pvec(N), 6))
cols = []
for k in range(4000):  # random rank<=2 N, rank-1, and ordinary contractions I (x) |x><y|
    r = rng.integers(1, 3)
    A = rng.standard_normal((6, r)) + 1j * rng.standard_normal((6, r)); B = rng.standard_normal((6, r)) + 1j * rng.standard_normal((6, r))
    cols.append(pvec(A @ B.conj().T))
for k in range(2000):
    x = rng.standard_normal(3) + 1j * rng.standard_normal(3); y = rng.standard_normal(3) + 1j * rng.standard_normal(3)
    if k < 200: y = x
    if 200 <= k < 400: y = np.cross(x.conj(), rng.standard_normal(3)).conj()
    cols.append(pvec(np.kron(np.eye(2), np.outer(x, y.conj())) / (np.linalg.norm(x) * np.linalg.norm(y))))
Pm = np.array(cols).T  # 4 x m
# variables: w (m), lambda ; constraint Pm w + lambda*dims <= Tv  (remainder r = Tv - Pm w >= lambda dims); maximise lambda
m = Pm.shape[1]
res = linprog(np.r_[np.zeros(m), -1], A_ub=np.c_[Pm, dims], b_ub=Tv, bounds=[(0, None)] * m + [(None, None)], method='highs')
print('(3) sector LP: max lambda =', -res.fun, '(negative => no decomposition  T = sum w X + R with R >= lambda I, lambda >= 0)')
r2 = linprog(np.r_[np.zeros(m), -1], A_ub=np.c_[Pm, dims], b_ub=Tv, bounds=[(0, None)] * m + [(-1e3, None)], method='highs')
# L-antisym / L-sym ratio over pieces
ratio = (Pm[2] + Pm[3]) / (Pm[0] + Pm[1])
print('    min over pieces of (L-anti trace)/(L-sym trace) =', ratio.min(), ' T has', (Tv[2] + Tv[3]) / (Tv[0] + Tv[1]))
