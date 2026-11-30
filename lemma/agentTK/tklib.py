"""agentTK library: thick-charge decomposition of the integrated single-click form.
C = s1 D1 + s2 D2 (SVD, D_k = x_k y_k^dag), E = s1 D1 - s2 D2, T_i = Tr_i E.
int_0^1 q_{m,x}(T) dx = sum_A w_A I(tau_A),  I(tau_A) = int_0^1 prod_{j in A}(1 - x tau_j) dx.
"""
import numpy as np, itertools
from fractions import Fraction as Fr
from math import comb

d = 3
VI = np.eye(3).reshape(9)            # vec(I) in (r,c) row-major


# ---------------- rank-2 data ----------------
def svd2(X, Y):
    """C = X Y^dag (D x 2 each). Returns s1>=s2, x1,y1,x2,y2 orthonormal (SVD)."""
    Qx, Rx = np.linalg.qr(X); Qy, Ry = np.linalg.qr(Y)
    U, s, Vh = np.linalg.svd(Rx @ Ry.conj().T)
    Xs = Qx @ U; Ys = Qy @ Vh.conj().T
    return s, Xs[:, 0], Ys[:, 0], Xs[:, 1], Ys[:, 1]


def tr_site(x, y, i, n):
    """Tr_i (x y^dag) as dense 3^{n-1} matrix."""
    X = np.moveaxis(x.reshape((3,) * n), i, 0).reshape(3, -1)
    Y = np.moveaxis(y.reshape((3,) * n), i, 0).reshape(3, -1)
    return X.T @ Y.conj()      # sum_k X_k Y_k^dag


def opT(M, m):
    """dense 3^m x 3^m -> (9,)*m interleaved (r_j,c_j)."""
    T = M.reshape((3,) * (2 * m))
    perm = [a for j in range(m) for a in (j, m + j)]
    return T.transpose(perm).reshape((9,) * m)


def apply1(G, T, j):
    return np.moveaxis(np.tensordot(G, T, axes=([1], [j])), 0, j)


# ---------------- integrated Werner form ----------------
def qx(T, x):
    """q_{m,x}(T) = sum_J (-x)^|J| ||Tr_J T||^2 for T in (9,)*m form."""
    G = np.eye(9) - x * np.outer(VI, VI)
    S = T
    for j in range(T.ndim):
        S = apply1(G, S, j)
    return np.vdot(T, S).real


def qint(T):
    m = T.ndim
    xs, ws = np.polynomial.legendre.leggauss(m // 2 + 1)
    xs = (xs + 1) / 2; ws = ws / 2
    return sum(w * qx(T, x) for x, w in zip(xs, ws))


def Iint(taus):
    p = np.poly1d([1.0])
    for t in taus:
        p = p * np.poly1d([-t, 1.0])
    P = p.integ()
    return P(1.0) - P(0.0)


def Iexact(taus):
    """exact rational int_0^1 prod(1 - x tau) dx for rational/int taus."""
    coef = [Fr(1)]
    for t in taus:
        t = Fr(t)
        new = [Fr(0)] * (len(coef) + 1)
        for a, c in enumerate(coef):
            new[a] += c; new[a + 1] -= c * t
        coef = new
    return sum(c / (a + 1) for a, c in enumerate(coef))


# ---------------- local supports and decomposition ----------------
def rng_proj(M, tol=1e-9):
    U, s, _ = np.linalg.svd(M, full_matrices=False)
    r = int((s > tol * max(s[0], 1e-300)).sum()) if s.size and s[0] > 1e-14 else 0
    return U[:, :r] @ U[:, :r].conj().T


def local_dirs(T, mode='PQ', tol=1e-9):
    """For each site j: (tau_j, uhat_j). mode 'PQ' = user's (range x co-range) support,
    mode 'V' = local operator support (finer)."""
    out = []
    m = T.ndim
    for j in range(m):
        Mj = np.moveaxis(T, j, 0).reshape(9, -1)
        if mode == 'V':
            Pv = rng_proj(Mj, tol)
            u = Pv @ VI
        else:
            A = Mj.reshape(3, 3, -1)
            P = rng_proj(A.reshape(3, -1), tol)                       # rows r
            Q = rng_proj(A.transpose(1, 0, 2).conj().reshape(3, -1), tol)  # kets of co-range
            u = (P @ Q).reshape(9)                                    # vec(PQ)
        tau = np.vdot(u, u).real
        out.append((tau, u / np.sqrt(tau) if tau > 1e-12 else None))
    return out


def weights(T, dirs):
    """w_A, as array of shape (2,)*m, index 1 = trace direction active at that site."""
    S = T
    m = T.ndim
    for j, (tau, u) in enumerate(dirs):
        if u is None:
            U = np.eye(9)[[1, 0, 2, 3, 4, 5, 6, 7, 8]]  # dummy: nothing in trace dir (weight 0 checked below)
            U = np.eye(9)
            Sj = apply1(U, S, j)
            S = Sj
            continue
        B = np.linalg.qr(np.column_stack([u, np.random.default_rng(j).standard_normal((9, 8))]))[0]
        B[:, 0] = u  # fix phase
        S = apply1(B.conj().T, S, j)
    P2 = np.abs(S) ** 2
    for j, (tau, u) in enumerate(dirs):
        if u is None:
            red = np.stack([P2.sum(axis=j), np.zeros_like(P2.sum(axis=j))], axis=j)
        else:
            a = np.take(P2, [0], axis=j).squeeze(j)
            b = P2.sum(axis=j) - a
            red = np.stack([b, a], axis=j)
        P2 = red
    return P2


# ---------------- thin/thick coefficients ----------------
def F(k, l):
    return Iexact([3] * k + [2] * l)


def ck(k, L=80):
    """c_k = -inf over thin patterns (any number of tau in [0,2]) of I; vertices suffice."""
    if k == 0:
        return Fr(0)
    return max(Fr(0), -min(F(k, l) for l in range(L)))


CK = [float(ck(k)) for k in range(12)]


def analyse_T(T, tol_thick=1e-6):
    """returns dict with qint, decomposition sum, neg part (PQ & V), thick charge Theta."""
    m = T.ndim
    res = {'qint': qint(T), 'norm2': np.vdot(T, T).real}
    for mode in ('PQ', 'V'):
        dirs = local_dirs(T, mode)
        taus = [t for t, _ in dirs]
        W = weights(T, dirs)
        tot = 0.0; neg = 0.0; theta = 0.0; wk = np.zeros(m + 1)
        for A in itertools.product([0, 1], repeat=m):
            w = W[A]
            if w < 1e-16:
                continue
            ta = [taus[j] for j in range(m) if A[j]]
            I = Iint(ta)
            tot += w * I
            neg += w * max(0.0, -I)
            k = sum(1 for t in ta if t > 3 - tol_thick)
            wk[k] += w
            theta += w * CK[k]
        res[mode] = dict(taus=taus, dec=tot, neg=neg, theta=theta, wk=wk)
    return res


# ---------------- global quantities ----------------
def Bnorm2(x, y, n):
    """||B(x,y)||^2 = <x(x)y, (I-F)^{(x)n} x(x)y>."""
    w0 = np.multiply.outer(x.reshape((3,) * n), y.reshape((3,) * n))
    w = w0
    for i in range(n):
        w = w - np.swapaxes(w, i, n + i)
    return np.vdot(w0, w).real


def full_analysis(s, x1, y1, x2, y2, n, verbose=True, doB=True):
    s1, s2 = s
    S = s1 ** 2 + s2 ** 2
    S1 = 0.0; out = []; normT = 0.0
    for i in range(n):
        Ti = tr_site(x1, y1, i, n); Ui = tr_site(x2, y2, i, n)
        S1 += np.linalg.norm(s1 * Ti + s2 * Ui) ** 2
        T = opT(s1 * Ti - s2 * Ui, n - 1)
        out.append(analyse_T(T))
    SB = s1 ** 2 * Bnorm2(x1, y1, n) + s2 ** 2 * Bnorm2(x2, y2, n) if doB else np.nan
    Q = sum(r['qint'] for r in out)
    R = dict(S=S, S1=S1, SB=SB, sumq=Q, idD=2 * S - 2 * SB - Q - S1,
             thetaPQ=sum(r['PQ']['theta'] for r in out), negPQ=sum(r['PQ']['neg'] for r in out),
             negV=sum(r['V']['neg'] for r in out), per=out)
    if verbose:
        print(f"S={S:.6f} S1={S1:.6f} S1/S={S1/S:.6f} SB={SB:.6f} sum int q={Q:.6f} identity(D) resid={R['idD']:.2e}")
        print(f"  2SB={2*SB:.6f}  -sum int q={-Q:.6f}  negPQ={R['negPQ']:.6f}  negV={R['negV']:.6f}  Theta(c_k)={R['thetaPQ']:.6f}")
    return R


def budget(s, x1, y1, x2, y2, n, per):
    """user's (TF-budget) RHS 2 sum_{i<j} t_ij (1 - 1/tau_{i->j} - 1/tau_{j->i})_+ , t_ij=||Tr_ij R||^2, R=s1 x1 y1^dag.
    per = list of analyse_T results for T_i (PQ taus indexed by remaining sites)."""
    def tau(i, j):
        jj = j if j < i else j - 1
        return per[i]['PQ']['taus'][jj]
    X = x1.reshape((3,) * n); Y = y1.reshape((3,) * n)
    tot = 0.; tsum = 0.; rows = []
    for i, j in itertools.combinations(range(n), 2):
        a = np.moveaxis(X, [i, j], [0, 1]).reshape(9, -1); b = np.moveaxis(Y, [i, j], [0, 1]).reshape(9, -1)
        tij = s[0] ** 2 * np.linalg.norm(a.T @ b.conj()) ** 2
        ti, tj = tau(i, j), tau(j, i)
        inv = lambda t: 1 / t if t > 1e-9 else np.inf
        c = max(0., 1 - inv(ti) - inv(tj))
        tot += 2 * tij * c; tsum += tij; rows.append((i, j, tij, ti, tj))
    return tot, tsum, rows


def triple_norm(s, x1, y1, n):
    X = x1.reshape((3,) * n); Y = y1.reshape((3,) * n); tot = 0.
    for J in itertools.combinations(range(n), 3):
        a = np.moveaxis(X, list(J), [0, 1, 2]).reshape(27, -1); b = np.moveaxis(Y, list(J), [0, 1, 2]).reshape(27, -1)
        tot += s[0] ** 2 * np.linalg.norm(a.T @ b.conj()) ** 2
    return tot
