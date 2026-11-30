"""Symmetric range, ARBITRARY co-range.

For a range plane with orthonormal frame x_1, x_2 in Sym^n(C^3), min over all co-ranges of q_{n,s}(C)/||C||^2
(C = x_1 y_1^dag + x_2 y_2^dag, y_a in (C^3)^{(x)n} arbitrary) is lambda_min of the Hermitian form
    q = sum_{a,b} <y_b| G_ba |y_a>.
G commutes with the diagonal S_n action on (y_1, y_2) (x symmetric), so lambda_min(G) = min over S_n-irreps lambda
(<= 3 rows).  Each lambda occurs in Fix(S_mu) for the Young subgroup of a balanced mu = (n1,n2,n3), because
K_{lambda,mu} > 0 iff lambda dominates mu, and every partition with <= 3 parts dominates the balanced one.
Hence [proved]:  min over all co-ranges = min over co-ranges in Sym^{n1} (x) Sym^{n2} (x) Sym^{n3}   (block-symmetric).

Reduced form (normalised occupation bases; blocks i = 1,2,3; traced counts j_i per block, j = sum j_i):
  G_ba[b',b] = sum_{j-vec} prod_i C(n_i,j_i) (-s)^j  sum_{w,w'} H_ab[w,w'] prod_i T_i[w'_i, w_i, b'_i, b_i]
  H_ab = P X_a^dag X_b P^T, X_a[k,o] = x_a[k+o] sqrt(mult k mult o / mult(k+o)) (split Sym^n -> Sym^{n-j} (x) Sym^j),
  P : Sym^j -> (x)_i Sym^{j_i} (isometric embedding), T_i[w',w,b',b] = sum_v S_i[(v,w'),b'] S_i[(v,w),b],
  S_i : Sym^{n_i} -> Sym^{n_i-j_i} (x) Sym^{j_i}.
"""
import numpy as np
from math import comb
from functools import lru_cache
from sym_core import basis, mult


@lru_cache(None)
def split(N, j):
    """S[(v,w), b] as dense array of shape (D_{N-j}, D_j, D_N)"""
    Bv, Bw, Bb = basis(N - j), basis(j), basis(N)
    ib = {t: i for i, t in enumerate(Bb)}
    S = np.zeros((len(Bv), len(Bw), len(Bb)))
    for iv, v in enumerate(Bv):
        for iw, w in enumerate(Bw):
            b = tuple(a + c for a, c in zip(v, w))
            S[iv, iw, ib[b]] = np.sqrt(mult(v) * mult(w) / mult(b))
    return S


@lru_cache(None)
def Tblock(N, j):
    S = split(N, j)
    return np.einsum('vxb,vyc->xybc', S, S)   # T[w', w, b', b] with x=w', y=w, b=b', c=b


@lru_cache(None)
def Pemb(j1, j2, j3):
    """P[(w1,w2,w3), o]: Sym^j -> Sym^j1 (x) Sym^j2 (x) Sym^j3"""
    j = j1 + j2 + j3
    B1, B2, B3, Bo = basis(j1), basis(j2), basis(j3), basis(j)
    io = {t: i for i, t in enumerate(Bo)}
    P = np.zeros((len(B1), len(B2), len(B3), len(Bo)))
    for a, w1 in enumerate(B1):
        for b, w2 in enumerate(B2):
            for c, w3 in enumerate(B3):
                o = tuple(p + q + r for p, q, r in zip(w1, w2, w3))
                P[a, b, c, io[o]] = np.sqrt(mult(w1) * mult(w2) * mult(w3) / mult(o))
    return P.reshape(-1, len(Bo))


def range_split(x, n, j):
    """X[k, o] for x in Sym^n (normalised basis)"""
    Bn = basis(n); ib = {t: i for i, t in enumerate(Bn)}
    S = split(n, j)   # S[(k,o), b]
    return np.einsum('kob,b->ko', S, x)


def Gform(xs, n, s, blocks=None):
    """the 2N x 2N Hermitian matrix of q on (y_1, y_2) in Sym^{n1}(x)Sym^{n2}(x)Sym^{n3}."""
    if blocks is None:
        n1 = -(-n // 3); n2 = -(-(n - n1) // 2); n3 = n - n1 - n2
        blocks = (n1, n2, n3)
    n1, n2, n3 = blocks
    Ds = [len(basis(m)) for m in blocks]
    N = Ds[0] * Ds[1] * Ds[2]
    na = len(xs)
    G = np.zeros((na, na, N, N), dtype=complex)    # G[b, a, beta', beta]
    for j1 in range(n1 + 1):
        T1 = Tblock(n1, j1)
        for j2 in range(n2 + 1):
            T2 = Tblock(n2, j2)
            for j3 in range(n3 + 1):
                T3 = Tblock(n3, j3)
                j = j1 + j2 + j3
                c = comb(n1, j1) * comb(n2, j2) * comb(n3, j3) * (-s) ** j
                P = Pemb(j1, j2, j3)
                Xs = [range_split(x, n, j) for x in xs]
                d1, d2, d3 = len(basis(j1)), len(basis(j2)), len(basis(j3))
                for a in range(na):
                    for b in range(na):
                        H = P @ (Xs[a].conj().T @ Xs[b]) @ P.T          # H[w, w']
                        H = H.reshape(d1, d2, d3, d1, d2, d3)
                        # sum_{w,w'} H[w,w'] T1[w'1,w1,b'1,b1] T2[...] T3[...]
                        R = np.einsum('xyzuvw,uxpq->yzvwpq', H, T1, optimize=True)
                        R = np.einsum('yzvwpq,vyrs->zwpqrs', R, T2, optimize=True)
                        R = np.einsum('zwpqrs,wztu->prtqsu', R, T3, optimize=True)
                        G[b, a] += c * R.reshape(N, N)
    M = np.block([[G[b, a] for a in range(na)] for b in range(na)])
    return (M + M.conj().T) / 2, blocks


def min_corange(xs, n, s, blocks=None):
    # orthonormalise the frame
    X = np.array(xs).T
    Q, _ = np.linalg.qr(X)
    M, bl = Gform([Q[:, 0], Q[:, 1]], n, s, blocks)
    ev, V = np.linalg.eigh(M)
    return ev[0], V[:, 0], bl


def Kform(ys, n, s, blocks):
    """form of q in the symmetric range frame (x_1, x_2) for fixed block-symmetric co-range vectors ys:
    q = sum_ab x_a^dag K_ab x_b.  Returns the 2D x 2D matrix [[K_ab]]."""
    n1, n2, n3 = blocks
    Ds = [len(basis(m)) for m in blocks]
    D = len(basis(n)); na = len(ys)
    Yt = [y.reshape(Ds) for y in ys]
    K = np.zeros((na, na, D, D), dtype=complex)
    for j1 in range(n1 + 1):
        S1 = split(n1, j1)
        for j2 in range(n2 + 1):
            S2 = split(n2, j2)
            for j3 in range(n3 + 1):
                S3 = split(n3, j3)
                j = j1 + j2 + j3
                c = comb(n1, j1) * comb(n2, j2) * comb(n3, j3) * (-s) ** j
                P = Pemb(j1, j2, j3)
                L = split(n, j)          # L[k, o, beta]
                Ysp = [np.einsum('vxa,uyb,tzc,abc->vutxyz', S1, S2, S3, Y, optimize=True) for Y in Yt]
                Ysp = [Y.reshape(Y.shape[0] * Y.shape[1] * Y.shape[2], -1) for Y in Ysp]   # [v, w]
                for a in range(na):
                    for b in range(na):
                        Mba = Ysp[b].conj().T @ Ysp[a]          # [w', w]
                        Z = P.T @ Mba @ P                       # [o', o]
                        K[a, b] += c * np.einsum('kob,po,kpc->bc', L, Z, L, optimize=True)
    M = np.block([[K[a, b] for b in range(na)] for a in range(na)])
    return (M + M.conj().T) / 2


def alternate(xs, n, s, iters=30, blocks=None, tol=1e-12, verbose=False):
    """alternating minimisation over (symmetric range plane, arbitrary co-range plane). Returns history."""
    import scipy.linalg as sl
    D = len(basis(n)); hist = []
    for it in range(iters):
        lam, v, bl = min_corange(xs, n, s, blocks)
        hist.append(lam)
        if verbose: print(f"   it {it}: lambda_min over co-range = {lam:+.10e}", flush=True)
        if it > 2 and abs(hist[-2] - hist[-1]) < tol * max(1e-300, abs(hist[-1])) + 1e-16:
            break
        N = len(v) // 2
        ys = [v[:N], v[N:]]
        K = Kform(ys, n, s, bl)
        Gm = np.array([[ys[b].conj() @ ys[a] for b in range(2)] for a in range(2)])   # Nrm_ab = y_b^dag y_a
        Nrm = np.kron(Gm, np.eye(D))
        Nrm = (Nrm + Nrm.conj().T) / 2 + 1e-14 * np.eye(2 * D)
        ev, V = sl.eigh(K, Nrm)
        xs = [V[:D, 0], V[D:, 0]]
        if np.linalg.matrix_rank(np.array(xs).T, tol=1e-10) < 2:   # degenerate: perturb
            xs[1] = xs[1] + 1e-6 * np.random.default_rng(it).standard_normal(D)
    return hist, xs
