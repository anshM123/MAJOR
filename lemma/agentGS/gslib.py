"""agentGS library: GSCI (logical-site contraction) at s = 2/5.
GSCI (REM.md sec.4, V4c):  R_n(C) >= (1-s) * min_{i,A,B} R_{n-1}(C'),  C' = sum_m (A Y)_m (B Z)_m^dag,
A,B : C^2_L (x) C^3_i -> C^2.  For rank-2 C the pieces are exactly the rank<=2 operators X with
ran X in V_Y^i = span{<a|_i y_k}, ran X^dag in V_Z^i = span{<a|_i z_k}.
g_i(C) := min_{A,B} R_{n-1}(C') is computed in orthonormal coordinates: X = sum_pq M_pq u_p v_q^dag,
R_{n-1}(X) = m^dag Q m / |m|^2 (m = vec M), M of rank <= 2.  lambda_min(Q) is a rigorous lower bound for g_i.
"""
import sys, itertools, numpy as np, torch
sys.path.insert(0, '/home/user/MAJOR/lemma/agentGS')
from remlib import q, R, nrm2, mu, s0, CD, from_YZ, rank2_factors, rand_YZ, Mn_point, tilted, spinflip, kron
torch.set_num_threads(2)

_ein = {}


def ptr_list_b(k):
    if k in _ein: return _ein[k]
    L = 'abcdefghijklmnop'; Rr = 'ABCDEFGHIJKLMNOP'
    out = []
    for J in itertools.product([0, 1], repeat=k):
        ins = 'z' + ''.join(L[i] for i in range(k)) + ''.join(L[i] if J[i] else Rr[i] for i in range(k))
        o = 'z' + ''.join(L[i] for i in range(k) if not J[i]) + ''.join(Rr[i] for i in range(k) if not J[i])
        out.append((sum(J), ins + '->' + o))
    _ein[k] = out
    return out


def wgram(X, k, s=s0):
    """X: (m, 3^k, 3^k) stack -> m x m Hermitian Gram  G_ab = sum_J (-s)^|J| <Tr_J X_a, Tr_J X_b>"""
    m = X.shape[0]
    T = X.reshape(m, *([3] * (2 * k)))
    G = 0
    for j, st in ptr_list_b(k):
        A = torch.einsum(st, T).reshape(m, -1)
        G = G + (-s) ** j * (A.conj() @ A.T)
    return G


def sv6(Y, n, i):
    """rows y_{k,a} = <a|_i y_k  (k major), shape (6, 3^{n-1})"""
    return Y.T.reshape(2, *([3] * n)).movedim(i + 1, 1).reshape(6, -1)


def onb(Ys, tol=1e-9):
    """Ys (6,D) numpy -> T (r,6) with rows of T@Ys orthonormal spanning span(Ys)"""
    U, S, Vh = np.linalg.svd(Ys, full_matrices=False)
    r = int((S > tol * max(S[0], 1e-300)).sum())
    T = (U[:, :r].conj().T) / S[:r, None]
    return T


def qmat(Y, Z, n, i, s=s0, tol=1e-9):
    """returns Q (rY*rZ square, orthonormal coords), TY, TZ, Ys, Zs (numpy)"""
    Ys = sv6(Y, n, i).detach().numpy(); Zs = sv6(Z, n, i).detach().numpy()
    TY = onb(Ys, tol); TZ = onb(Zs, tol)
    U = TY @ Ys; V = TZ @ Zs
    rY, rZ = len(U), len(V)
    ops = np.einsum('pa,qb->pqab', U, V.conj()).reshape(rY * rZ, U.shape[1], V.shape[1])
    Q = wgram(torch.tensor(ops), n - 1, s).numpy()
    Q = (Q + Q.conj().T) / 2
    return Q, TY, TZ, Ys, Zs


def _genmin_batch(Aq, Bn, reg=1e-13):
    """batched min generalized eigen: Aq,Bn (b,k,k) -> (vals (b,), vecs (b,k))"""
    ev, U = np.linalg.eigh(Bn)
    ev = np.maximum(ev, reg * ev[:, -1:] + 1e-300)
    W = U / np.sqrt(ev)[:, None, :]
    H = np.conj(np.swapaxes(W, 1, 2)) @ Aq @ W
    H = (H + np.conj(np.swapaxes(H, 1, 2))) / 2
    lam, V = np.linalg.eigh(H)
    x = W @ V[:, :, 0:1]
    return lam[:, 0], x[:, :, 0]


def rank2_min(Q, rY, rZ, b0=None, starts=64, iters=200, rng=None, tol=1e-13):
    """min over rank<=2 M (rY x rZ) of vec(M)^dag Q vec(M)/|M|^2, batched alternating exact minimisation.
    b0: optional list of initial b (rZ x 2).  Returns sorted list of (val, a, b)."""
    rng = rng or np.random.default_rng()
    Bs = [] if b0 is None else list(b0)
    for _ in range(starts):
        Bs.append(rng.standard_normal((rZ, 2)) + 1j * rng.standard_normal((rZ, 2)))
    b = np.array(Bs)  # (B, rZ, 2)
    nb = len(b)
    Q4 = Q.reshape(rY, rZ, rY, rZ)
    IY = np.eye(rY); IZ = np.eye(rZ)
    val = np.full(nb, np.inf)
    for it in range(iters):
        # fix b: vec(M)_{pq} = sum_m a_{pm} conj(b_{qm}) -> L[(p,q),(p',m)] = delta_pp' conj b_qm
        L = np.einsum('xy,bqm->bxqym', IY, b.conj()).reshape(nb, rY * rZ, rY * 2)
        Aq = np.conj(np.swapaxes(L, 1, 2)) @ Q @ L; Bn = np.conj(np.swapaxes(L, 1, 2)) @ L
        _, a = _genmin_batch(Aq, Bn); a = a.reshape(nb, rY, 2)
        # fix a: vec(M)_{pq} = sum_m a_pm conj(b_qm), linear in c = conj(b): L2[(p,q),(q',m)] = a_pm delta_qq'
        L2 = np.einsum('bpm,xy->bpxym', a, IZ).reshape(nb, rY * rZ, rZ * 2)
        Aq = np.conj(np.swapaxes(L2, 1, 2)) @ Q @ L2; Bn = np.conj(np.swapaxes(L2, 1, 2)) @ L2
        v2, c = _genmin_batch(Aq, Bn); b = c.reshape(nb, rZ, 2).conj()
        nrm = np.linalg.norm(b.reshape(nb, -1), axis=1)[:, None, None]; b = b / nrm
        if np.max(np.abs(v2 - val)) < tol: val = v2; break
        val = v2
    # recompute exact values
    M = np.einsum('bpm,bqm->bpq', a, b.conj()).reshape(nb, -1)
    num = np.einsum('bx,xy,by->b', M.conj(), Q, M).real; den = (np.abs(M) ** 2).sum(1)
    vals = num / den
    order = np.argsort(vals)
    return [(vals[k], a[k], b[k]) for k in order]


def to_AB(a, b, TY, TZ):
    """orthonormal-coordinate factors -> A,B (2x6) acting on site vectors"""
    return a.T @ TY, b.T @ TZ


def piece(Y, Z, n, i, A, B):
    yp = A @ sv6(Y, n, i); zp = B @ sv6(Z, n, i)
    return yp.T @ zp.conj()


def g_site(Y, Z, n, i, s=s0, starts=64, rng=None, b0=None, iters=200):
    Q, TY, TZ, Ys, Zs = qmat(Y, Z, n, i, s)
    rY, rZ = len(TY), len(TZ)
    res = rank2_min(Q, rY, rZ, b0=b0, starts=starts, rng=rng, iters=iters)
    lam = np.linalg.eigvalsh(Q)[0]
    return res, lam, (Q, TY, TZ)


def gsci_eval(Y, Z, n, s=s0, starts=128, rng=None, iters=300):
    """returns ratio_min (REM GSCI, min over sites), ratio_best (best site), R_n, list of g_i, list of lam_min_i, args"""
    rng = rng or np.random.default_rng(12345)
    with torch.no_grad():
        C = from_YZ(Y, Z); Rn = R(C, n, s).item()
    gs, lams, args = [], [], []
    for i in range(n):
        res, lam, (Q, TY, TZ) = g_site(Y, Z, n, i, s, starts=starts, rng=rng, iters=iters)
        gs.append(res[0][0]); lams.append(lam); args.append(to_AB(res[0][1], res[0][2], TY, TZ))
    return Rn / ((1 - s) * min(gs)), Rn / ((1 - s) * max(gs)), Rn, gs, lams, args
