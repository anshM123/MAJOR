"""agentREM library: q_{n,s} on rank-2 C = Y Z^dag over (C^3)^{(x)n}, one-site contractions, and the
removal-ratio functionals for variants V1-V4.  torch complex128, autograd for adversarial search."""
import itertools, math, numpy as np, torch
torch.set_num_threads(2)
CD = torch.complex128
s0 = 0.4
d = 3


def mu(n, s=s0):
    return (1 - 2 * s) * (1 - s) ** (n - 1)


_ein = {}


def ptr_list(n):
    """einsum strings for Tr_J over all subsets J (as (J, string))"""
    if n in _ein: return _ein[n]
    L = 'abcdefghijklmnop'; R = 'ABCDEFGHIJKLMNOP'
    out = []
    for J in itertools.product([0, 1], repeat=n):
        ins = ''.join(L[i] for i in range(n)) + ''.join(L[i] if J[i] else R[i] for i in range(n))
        o = ''.join(L[i] for i in range(n) if not J[i]) + ''.join(R[i] for i in range(n) if not J[i])
        out.append((sum(J), ins + '->' + o))
    _ein[n] = out
    return out


def q(C, n, s=s0):
    """q_{n,s}(C) for a dense C of shape (3^n, 3^n) (torch)"""
    if n == 0:
        return (C.abs() ** 2).sum() * (1 - 0)  # q_0 = |C|^2 (scalar)
    T = C.reshape([d] * (2 * n))
    tot = 0.
    for k, st in ptr_list(n):
        A = torch.einsum(st, T)
        tot = tot + (-s) ** k * (A.abs() ** 2).sum()
    return tot


def nrm2(C):
    return (C.abs() ** 2).sum()


def R(C, n, s=s0):
    return q(C, n, s) / nrm2(C)


def ptrace(C, n, i):
    T = C.reshape([d] * (2 * n))
    A = torch.diagonal(T, dim1=i, dim2=n + i).sum(-1)
    return A.reshape(d ** (n - 1), d ** (n - 1))


def blocks(C, n, i):
    """X_ab = <a|_i C |b>_i, shape (3,3,D',D')"""
    T = C.reshape([d] * (2 * n))
    T = T.movedim(i, 0).movedim(n + i, 1)
    D1 = d ** (n - 1)
    return T.reshape(d, d, D1, D1)


def contract(C, n, i, x, y):
    """<x|_i C |y>_i"""
    X = blocks(C, n, i)
    return torch.einsum('a,b,abij->ij', x.conj(), y, X)


def applyB(X, k, s=s0):
    T = X.reshape([d] * (2 * k))
    for j in range(k):
        tr = torch.diagonal(T, dim1=j, dim2=k + j).sum(-1)
        E = tr.unsqueeze(-1).unsqueeze(-1) * torch.eye(d, dtype=CD)
        E = E.movedim(2 * k - 2, j).movedim(2 * k - 1, k + j)
        T = T - s * E
    return T.reshape(d ** k, d ** k)


def forms(C, n, i, s=s0):
    """9x9 Hermitian forms A,Bm with q_{n-1}(<x|C|y>) = u^dag A u, ||<x|C|y>||^2 = u^dag Bm u, u = conj(x) (x) y"""
    X = blocks(C, n, i).reshape(9, d ** (n - 1), d ** (n - 1))
    BX = torch.stack([applyB(X[k], n - 1, s) for k in range(9)])
    A = torch.einsum('kij,lij->kl', X.conj(), BX)
    Bm = torch.einsum('kij,lij->kl', X.conj(), X)
    A = (A + A.conj().T) / 2; Bm = (Bm + Bm.conj().T) / 2
    return A, Bm


def gen_min(A, B):
    ev, U = np.linalg.eigh(B)
    keep = ev > max(1e-12 * ev.max(), 1e-9)  # absolute floor: C is normalised; excludes 0/0 contractions
    if keep.sum() == 0: return np.inf, None
    V = U[:, keep] / np.sqrt(ev[keep])
    lam, Wv = np.linalg.eigh(V.conj().T @ A @ V)
    return lam[0], V @ Wv[:, 0]


def prod_min(A, B, starts=12, rng=None, iters=200, init=None):
    """min over product u = xb (x) y of u^dag A u / u^dag B u (A,B numpy 9x9), alternating exact minimisation.
    returns best value and list of (val, xb, y) local minima."""
    rng = rng or np.random.default_rng()
    A4 = A.reshape(3, 3, 3, 3); B4 = B.reshape(3, 3, 3, 3)
    res = []
    inits = list(init or [])
    for k in range(starts):
        xb = rng.standard_normal(3) + 1j * rng.standard_normal(3); inits.append(xb / np.linalg.norm(xb))
    for xb in inits:
        val = np.inf
        for it in range(iters):
            Ay = np.einsum('a,abcd,c->bd', xb.conj(), A4, xb); By = np.einsum('a,abcd,c->bd', xb.conj(), B4, xb)
            l1, y = gen_min(Ay, By)
            if y is None: break
            y = y / np.linalg.norm(y)
            Ax = np.einsum('b,abcd,d->ac', y.conj(), A4, y); Bx = np.einsum('b,abcd,d->ac', y.conj(), B4, y)
            l2, xb = gen_min(Ax, Bx)
            if xb is None: break
            xb = xb / np.linalg.norm(xb)
            if abs(l2 - val) < 1e-14: val = l2; break
            val = l2
        res.append((val, xb, y))
    res.sort(key=lambda r: r[0])
    return res[0][0], res


def min_contraction(C, n, s=s0, starts=12, rng=None, sites=None, return_all=False):
    """m(C) = min_{i,x,y} R_{n-1}(<x|_i C|y>_i); returns (m, per-site mins, pool of (i,x,y,val))"""
    rng = rng or np.random.default_rng(0)
    per = []; pool = []
    with torch.no_grad():
        for i in (sites if sites is not None else range(n)):
            A, B = forms(C, n, i, s)
            m, res = prod_min(A.numpy(), B.numpy(), starts, rng)
            per.append(m)
            for (v, xb, y) in res:
                pool.append((i, xb.conj(), y, v))  # x = conj(xb)
    return min(per), per, pool


# ---------- objects ----------
def from_YZ(Y, Z):
    return Y @ Z.conj().T


def ket(v):
    return torch.tensor(v, dtype=CD)


def kron(*vs):
    out = vs[0]
    for v in vs[1:]: out = torch.kron(out, v)
    return out


def Mn_point(n, g=0, rng=None, generic=True):
    """c P_G^{(g)} (x) (x)|a_j><a_j| with random G, a_j (LU-generic)"""
    rng = rng or np.random.default_rng()
    def rv():
        v = rng.standard_normal(3) + 1j * rng.standard_normal(3); return torch.tensor(v / np.linalg.norm(v), dtype=CD)
    e = torch.eye(3, dtype=CD)
    if generic:
        Q, _ = np.linalg.qr(rng.standard_normal((3, 2)) + 1j * rng.standard_normal((3, 2)))
        G = torch.tensor(Q, dtype=CD)
        a = [rv() for _ in range(n)]
    else:
        G = e[:, :2]; a = [e[0] for _ in range(n)]
    Y = []; Z = []
    for k in range(2):
        f = [G[:, k] if j == g else a[j] for j in range(n)]
        Y.append(kron(*f))
    Y = torch.stack(Y, 1)
    return Y, Y.clone()


def tilted(n, theta):
    e = torch.eye(3, dtype=CD)
    G = e[:, :2]; a = e[0]; b = math.cos(theta) * e[0] + math.sin(theta) * e[1]
    Y = torch.stack([kron(G[:, k], *([a] * (n - 1))) for k in range(2)], 1)
    Z = torch.stack([kron(G[:, k], b, *([a] * (n - 2))) for k in range(2)], 1)
    return Y, Z


def spinflip(n, rng=None):
    """qubit-supported A sigma_y^{(x)n} with A antisymmetric rank 2 (embedded in qutrits), C = Y Z^dag"""
    rng = rng or np.random.default_rng()
    D2 = 2 ** n
    u = rng.standard_normal(D2) + 1j * rng.standard_normal(D2); v = rng.standard_normal(D2) + 1j * rng.standard_normal(D2)
    A = np.outer(u, v) - np.outer(v, u)
    sy = np.array([[0, -1j], [1j, 0]]); S = sy
    for _ in range(n - 1): S = np.kron(S, sy)
    Cq = A @ S
    idx = [int(''.join(map(str, w)), 3) for w in itertools.product([0, 1], repeat=n)]
    C = np.zeros((3 ** n, 3 ** n), complex); C[np.ix_(idx, idx)] = Cq
    U, sv, Vh = np.linalg.svd(C)
    Y = U[:, :2] * sv[:2]; Z = Vh[:2].conj().T
    return torch.tensor(Y, dtype=CD), torch.tensor(Z, dtype=CD)


def rank2_factors(C):
    U, sv, Vh = torch.linalg.svd(C)
    return U[:, :2] * sv[:2], Vh[:2].conj().T


def rand_YZ(n, rng=None):
    rng = rng or np.random.default_rng()
    D = 3 ** n
    Y = rng.standard_normal((D, 2)) + 1j * rng.standard_normal((D, 2))
    Z = rng.standard_normal((D, 2)) + 1j * rng.standard_normal((D, 2))
    return torch.tensor(Y, dtype=CD), torch.tensor(Z, dtype=CD)


# ---------- variant functionals (best site = max over i of per-site ratio) ----------
def egs_ratios(C, n, s=s0):
    """V2a (Z=(1-s)I): ratio_i = q_n / ((1-s) S_i), S_i = sum_ab q_{n-1}(X_ab) = q_n + s q_{n-1}(Tr_i C)"""
    qn = q(C, n, s)
    out = []
    for i in range(n):
        T = ptrace(C, n, i)
        Si = qn + s * q(T, n - 1, s)
        out.append(qn / ((1 - s) * Si))
    return out


def noclick_ratios(C, n, s=s0):
    """V2b (Z = c Q, Q = no-click separable): ratio_i = R_n / ((1-s) N_i/(|C|^2 - |T_i|^2/3)),
    N_i = q_n - (1-3s)/3 q_{n-1}(T_i)"""
    qn = q(C, n, s); c2 = nrm2(C)
    out = []
    for i in range(n):
        T = ptrace(C, n, i)
        Ni = qn - (1 - 3 * s) / 3 * q(T, n - 1, s)
        den = c2 - nrm2(T) / 3
        out.append((qn / c2) / ((1 - s) * Ni / den))
    return out
