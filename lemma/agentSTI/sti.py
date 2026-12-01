"""Agent STI: stability-carrying induction.  Core library.

C is stored as a complex ndarray of shape (3,)*n + (3,)*n  (row indices, then column indices).
"""
import numpy as np

S = 0.4
R = 0.6


def mu(n):
    return R ** n / 3.0


def nsites(C):
    return C.ndim // 2


def ptrace(C, i):
    n = nsites(C)
    return np.trace(C, axis1=i, axis2=n + i)


def q(C, s=S):
    """q_n(C) = <C, (x)_j (id - s I (x) Tr_j) C>."""
    n = nsites(C)
    X = C.copy()
    for j in range(n):
        T = np.trace(X, axis1=j, axis2=n + j)          # shape: 2n-2 axes
        T = np.expand_dims(np.expand_dims(T, j), n + j)  # reinsert axes
        eye_shape = [1] * (2 * n)
        eye_shape[j] = 3
        eye_shape[n + j] = 3
        X = X - s * T * np.eye(3).reshape([3 if k in (j, n + j) else 1 for k in range(2 * n)])
    return float(np.real(np.vdot(C, X)))


def nrm2(C):
    return float(np.real(np.vdot(C, C)))


def Rn(C):
    return q(C) / nrm2(C)


def contract(C, i, x, y):
    """<x|_i C |y>_i  on n-1 sites."""
    n = nsites(C)
    T = np.tensordot(C, x.conj(), axes=([i], [0]))   # removes row axis i; col axis i now at n-1+i-... careful
    # after removing axis i, the column axis of site i is at position n-1+i
    T = np.tensordot(T, y, axes=([n - 1 + i], [0]))
    return T


def from_vecs(us, vs, n):
    """C = sum_k u_k v_k^dagger with u_k, v_k in C^{3^n}."""
    M = sum(np.outer(u, v.conj()) for u, v in zip(us, vs))
    return M.reshape((3,) * (2 * n))


def to_mat(C):
    n = nsites(C)
    return C.reshape(3 ** n, 3 ** n)


def ket(s):
    v = np.zeros(3 ** len(s), dtype=complex)
    v[int(s, 3)] = 1.0
    return v


def haar_pair(rng):
    Z = (rng.standard_normal((3, 3)) + 1j * rng.standard_normal((3, 3))) / np.sqrt(2)
    Qm, Rm = np.linalg.qr(Z)
    Qm = Qm * (np.diag(Rm) / np.abs(np.diag(Rm)))
    return Qm[:, 0], Qm[:, 1]


def rand_unit(rng, d=3):
    v = rng.standard_normal(d) + 1j * rng.standard_normal(d)
    return v / np.linalg.norm(v)


# ---------------------------------------------------------------- distance to the equality cone
def _best_P(X):
    """max over rank-2 projectors P and phases th of Re e^{i th} Tr(P X); returns value, P, th."""
    best = (-1.0, None, 0.0)
    # coarse grid in theta then refine
    ths = np.linspace(0, 2 * np.pi, 73)[:-1]
    vals = []
    for th in ths:
        H = (np.exp(1j * th) * X + np.exp(-1j * th) * X.conj().T) / 2
        w = np.linalg.eigvalsh(H)
        vals.append(w[-1] + w[-2])
    k = int(np.argmax(vals))
    lo, hi = ths[k] - 2 * np.pi / 72, ths[k] + 2 * np.pi / 72
    for _ in range(30):
        m1 = lo + (hi - lo) / 3
        m2 = hi - (hi - lo) / 3
        f = []
        for th in (m1, m2):
            H = (np.exp(1j * th) * X + np.exp(-1j * th) * X.conj().T) / 2
            w = np.linalg.eigvalsh(H)
            f.append(w[-1] + w[-2])
        if f[0] < f[1]:
            lo = m1
        else:
            hi = m2
    th = (lo + hi) / 2
    H = (np.exp(1j * th) * X + np.exp(-1j * th) * X.conj().T) / 2
    w, V = np.linalg.eigh(H)
    P = V[:, 1:] @ V[:, 1:].conj().T
    return w[-1] + w[-2], P, th


def _spect_contract(C, i, vecs):
    """X = <a|C|a> over all sites j != i (vecs dict j->a_j); result 3x3 on site i."""
    n = nsites(C)
    T = C
    # contract from highest site index downwards so axis numbers stay valid
    order = sorted([j for j in range(n) if j != i], reverse=True)
    m = n
    for j in order:
        a = vecs[j]
        T = np.tensordot(T, a.conj(), axes=([j], [0]))  # row axis j removed; m-1 rows left
        m -= 1
        T = np.tensordot(T, a, axes=([m + j], [0]))
    return T  # 3x3


def sup_overlap(C, restarts=20, iters=60, rng=None, sites=None):
    """Lower bound (feasible E) on sup_{E in M_n,|E|=1} |<E,C>|^2/|C|^2, via alternating maximisation.
    Returns (value, info)."""
    if rng is None:
        rng = np.random.default_rng(0)
    n = nsites(C)
    N2 = nrm2(C)
    best = 0.0
    binfo = None
    if sites is None:
        sites = range(n)
    for i in sites:
        spect = [j for j in range(n) if j != i]
        starts = []
        # deterministic starts: computational basis vectors
        for _ in range(restarts):
            starts.append({j: rand_unit(rng) for j in spect})
        for b in range(3):
            starts.append({j: np.eye(3, dtype=complex)[b] for j in spect})
        for vecs in starts:
            val_old = -1
            for it in range(iters):
                X = _spect_contract(C, i, vecs)
                val, P, th = _best_P(X)
                if val - val_old < 1e-12 and it > 2:
                    break
                val_old = val
                # update each spectator vector: maximise Re e^{ith} Tr[(P (x) aa^*(x) others) C] over a_j
                for j in spect:
                    others = {k: vecs[k] for k in spect if k != j}
                    # build 3x3 (site j) operator M_j with Re e^{ith} a^* M_j a
                    # contract C with P on site i and others: get operator on site j
                    T = C
                    n_ = n
                    # contract others (descending)
                    idx = list(range(n))
                    m = n
                    rows = list(range(n))
                    # simple approach: build full tensor contraction via einsum
                    letters = 'abcdefghijklmnopqrstuvwxyz'
                    r_l = letters[:n]
                    c_l = letters[n:2 * n]
                    ops = [C]
                    subs = [r_l + c_l]
                    out = ''
                    for k in range(n):
                        if k == i:
                            ops.append(P.T)  # Tr(P X) = sum P[c,r] X[r,c]
                            subs.append(r_l[k] + c_l[k])
                        elif k == j:
                            out = r_l[k] + c_l[k]
                        else:
                            a = others[k]
                            ops.append(a.conj())
                            subs.append(r_l[k])
                            ops.append(a)
                            subs.append(c_l[k])
                    M = np.einsum(','.join(subs) + '->' + out, *ops)  # M[r,c]: value = sum conj(a_r) M[r,c] a_c
                    H = (np.exp(1j * th) * M + np.exp(-1j * th) * M.conj().T) / 2
                    w, V = np.linalg.eigh(H)
                    vecs[j] = V[:, -1]
            X = _spect_contract(C, i, vecs)
            val, P, th = _best_P(X)
            v = val ** 2 / 2 / N2
            if v > best:
                best = v
                binfo = (i, {k: vv.copy() for k, vv in vecs.items()}, P, th)
    return best, binfo


def dist2(C, **kw):
    """Upper bound on d(C)^2 (from a feasible E). Careful optimisation -> essentially exact."""
    v, _ = sup_overlap(C, **kw)
    return max(0.0, 1.0 - v), _


# ---------------------------------------------------------------- batched sup for n = 2
_TH = np.linspace(0, 2 * np.pi, 49)[:-1]


def _batched_best_theta(X, fine=False):
    """X: (B,3,3). Return th (B,), val (B,) maximizing lambda1+lambda2 of Herm(e^{ith}X)."""
    ths = _TH
    E = np.exp(1j * ths)[None, :, None, None]
    Xb = X[:, None]
    H = (E * Xb + np.conj(E) * np.conj(np.swapaxes(Xb, -1, -2))) / 2
    w = np.linalg.eigvalsh(H)
    f = w[..., 1] + w[..., 2]
    k = np.argmax(f, axis=1)
    th = ths[k]
    step = ths[1] - ths[0]
    lo = th - step
    hi = th + step
    iters = 40 if fine else 12
    for _ in range(iters):
        m1 = lo + (hi - lo) / 3
        m2 = hi - (hi - lo) / 3
        ff = []
        for m in (m1, m2):
            e = np.exp(1j * m)[:, None, None]
            Hm = (e * X + np.conj(e) * np.conj(np.swapaxes(X, -1, -2))) / 2
            ww = np.linalg.eigvalsh(Hm)
            ff.append(ww[:, 1] + ww[:, 2])
        better = ff[0] < ff[1]
        lo = np.where(better, m1, lo)
        hi = np.where(better, hi, m2)
    th = (lo + hi) / 2
    e = np.exp(1j * th)[:, None, None]
    Hm = (e * X + np.conj(e) * np.conj(np.swapaxes(X, -1, -2))) / 2
    ww, V = np.linalg.eigh(Hm)
    return th, ww[:, 1] + ww[:, 2], V


def sup2_batch(Cs, restarts=8, iters=40, rng=None):
    """Cs: (K,3,3,3,3) n=2 operators. Returns lower bound (feasible E) on sup overlap^2/|C|^2, shape (K,)."""
    if rng is None:
        rng = np.random.default_rng(12345)
    K = Cs.shape[0]
    N2 = np.real(np.einsum('kabcd,kabcd->k', Cs.conj(), Cs))
    best = np.zeros(K)
    for i in (0, 1):
        # put P-site first: T[k, rP, rS, cP, cS]
        T = Cs if i == 0 else np.transpose(Cs, (0, 2, 1, 4, 3))
        # starts: basis vectors + random
        A = []
        for b in range(3):
            A.append(np.tile(np.eye(3, dtype=complex)[b], (K, 1)))
        for _ in range(restarts):
            v = rng.standard_normal((K, 3)) + 1j * rng.standard_normal((K, 3))
            A.append(v / np.linalg.norm(v, axis=1, keepdims=True))
        A = np.stack(A, 1)  # (K, m, 3)
        m = A.shape[1]
        Tm = np.repeat(T[:, None], m, axis=1).reshape(K * m, 3, 3, 3, 3)
        a = A.reshape(K * m, 3)
        for it in range(iters):
            X = np.einsum('bs,bpsqt,bt->bpq', a.conj(), Tm, a)
            th, val, V = _batched_best_theta(X)
            P = np.einsum('bpk,bqk->bpq', V[:, :, 1:], V[:, :, 1:].conj())
            M = np.einsum('bqp,bpsqt->bst', P, Tm)  # Tr(P X) = sum P[q,p] X[p,q]
            e = np.exp(1j * th)[:, None, None]
            H = (e * M + np.conj(e) * np.conj(np.swapaxes(M, -1, -2))) / 2
            w, U = np.linalg.eigh(H)
            a = U[:, :, -1]
        X = np.einsum('bs,bpsqt,bt->bpq', a.conj(), Tm, a)
        th, val, V = _batched_best_theta(X, fine=True)
        v = (val ** 2 / 2).reshape(K, m).max(1) / N2
        best = np.maximum(best, v)
    return best


def contract_batch(C, i, xs, ys):
    """batched <x|_i C |y>_i for n=3 C; xs, ys (K,3). returns (K,3,3,3,3)."""
    n = nsites(C)
    letters = 'abcdefgh'
    r = list(letters[:n])
    c = list(letters[n:2 * n])
    sub_in = ''.join(r) + ''.join(c)
    out = 'k' + ''.join(r[:i] + r[i + 1:]) + ''.join(c[:i] + c[i + 1:])
    return np.einsum(sub_in + ',k' + r[i] + ',k' + c[i] + '->' + out, C, xs.conj(), ys)


def haar_pairs(K, rng):
    Z = (rng.standard_normal((K, 3, 3)) + 1j * rng.standard_normal((K, 3, 3))) / np.sqrt(2)
    Qm, Rm = np.linalg.qr(Z)
    d = np.diagonal(Rm, axis1=1, axis2=2)
    Qm = Qm * (d / np.abs(d))[:, None, :]
    return Qm[:, :, 0], Qm[:, :, 1]


# ---------------------------------------------------------------- inductive step at n = 3
PHIS = {
    'd2': lambda x: x,
    'min(d2,.25)': lambda x: np.minimum(x, 0.25),
    'min(d2,.1)': lambda x: np.minimum(x, 0.1),
    'd2/(1+d2)': lambda x: x / (1 + x),
}
CS = [1 / 3, 1 / 2, 2 / 3, 1.0]


def step_data(C, K=1000, rng=None, restarts=4, iters=30):
    """For n=3 C and each site i: samples of (|C_U|^2, d^2(C_U)) plus p_i, b_i, |C|^2."""
    if rng is None:
        rng = np.random.default_rng(7)
    n = nsites(C)
    N2 = nrm2(C)
    out = []
    xs, ys = haar_pairs(K, rng)
    for i in range(n):
        CU = contract_batch(C, i, xs, ys)
        w = np.real(np.einsum('kabcd,kabcd->k', CU.conj(), CU))
        sup = sup2_batch(CU, restarts=restarts, iters=iters, rng=np.random.default_rng(11))
        d2 = np.clip(1 - sup, 0, 1)
        T = ptrace(C, i)
        out.append(dict(w=w / N2, d2=d2, p=nrm2(T) / N2, b=q(T) / N2))
    return out


def step_ratio(data, d2C, c, phi, n=3):
    """max_i LB_i / (mu_n (1 + c phi(d(C))) |C|^2), with Haar average replaced by sample mean
    (except the exact part (1-p/3)). Returns ratio, per-site values, stderr."""
    res = []
    for D in data:
        # exact: 8 E|C_U|^2 = (1 - p/3); MC only for the phi part
        g = 8 * D['w'] * phi(D['d2'])
        lb = mu(n - 1) * ((1 - D['p'] / 3) + c * g.mean()) - D['b'] / 15
        se = mu(n - 1) * c * g.std() / np.sqrt(len(g))
        res.append((lb, se))
    rhs = mu(n) * (1 + c * phi(np.array(d2C)))
    lbs = np.array([r[0] for r in res])
    k = int(np.argmax(lbs))
    return lbs[k] / rhs, lbs / rhs, res[k][1] / rhs
