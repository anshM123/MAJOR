"""EXACT rational certificate that v = D(n,k) (qubit letters, embedded in qutrits) is NOT an anchor at s = 2/5:
find a rational X = sum_{p,q} x_pq |d_p><d_q| (unnormalised Dicke d_a = sum_{|x|=a}|x>) with  <x|(M_v^Gamma - R^{(x)n})|x> > 0.

All objects live in the S_n-commutant; on S = End(Sym^n C^2) we use (exact integers/Fractions):
  <d_p|Z^{T_J}|d_q>, Z=|d_a><d_b|, |J|=k : sum_{al,be} C(k,al)C(m,a-al)C(k,be)C(m,b-be),   p=a-al+be, q=b-be+al
  <d_p|Tr_J(Z) (x) 1_J|d_q>             : sum_{c,e}  C(k,c)C(k,e)C(m,a-c)C(m,b-c),         p=a-c+e,  q=b-c+e
  P Z P = sum_{pq} <d_p|Z|d_q>/(C_p C_q) |d_p><d_q|  (P = projector on Sym, Z S_n-invariant), <d_a|d_b> = delta_ab C_a.
Identity (proved in UA.md):  <u (x) w | M^Gamma | x> = Tr( X A_u G^{-1} B_w^T ),  A_u = Lam^{(x)n}(u v^T), B_w = Xi^{(x)n}(w v^T),
  G = Lam^{(x)n}(v v^T),  Lam = Tr(.)1 - s id,  Xi = T - s id  (v real);  <y|R|x> = Tr(Y^T R(X)),  R = (id - s T)^{(x)n}.
For u, w, v symmetric all of A_u, B_w, G lie in the commutant, so only their Sym-blocks enter.
"""
from fractions import Fraction as Fr
from math import comb
import numpy as np, sys


def C(n, k):
    return comb(n, k) if 0 <= k <= n else 0


def maps(n, s):
    """coefficient tensors in the d-basis:  Map(|d_a><d_b|) = sum_{pq} T[(p,q,a,b)] |d_p><d_q|  (Sym-block)."""
    Lam, Xi, Rf = {}, {}, {}
    for k in range(n + 1):
        m = n - k
        cl = C(n, k) * (-s) ** (n - k)
        cr = C(n, k) * (-s) ** k
        for a in range(n + 1):
            for b in range(n + 1):
                for x in range(k + 1):
                    w1 = C(k, x) * C(m, a - x)
                    if not w1: continue
                    for y in range(k + 1):
                        w2 = C(k, y) * C(m, b - y)
                        if w2:
                            p, q = a - x + y, b - y + x
                            cnt = w1 * w2
                            Xi[(p, q, a, b)] = Xi.get((p, q, a, b), 0) + cl * Fr(cnt, C(n, p) * C(n, q))
                            Rf[(p, q, a, b)] = Rf.get((p, q, a, b), 0) + cr * cnt   # <d_p|R(|d_a><d_b|)|d_q> (form)
                        p, q = a - x + y, b - x + y
                        if p <= n and q <= n:
                            cnt = C(k, x) * C(k, y) * C(m, a - x) * C(m, b - x)
                            if cnt:
                                Lam[(p, q, a, b)] = Lam.get((p, q, a, b), 0) + cl * Fr(cnt, C(n, p) * C(n, q))
    return Lam, Xi, Rf


def apply(T, Z, n):
    out = [[Fr(0)] * (n + 1) for _ in range(n + 1)]
    for (p, q, a, b), c in T.items():
        z = Z[a][b]
        if z: out[p][q] += c * z
    return out


def mul(A, B, n):
    """(sum A_ab |d_a><d_b|)(sum B_cd |d_c><d_d|) with <d_b|d_c> = delta C_b"""
    return [[sum(A[i][j] * C(n, j) * B[j][l] for j in range(n + 1)) for l in range(n + 1)] for i in range(n + 1)]


def inv_diag_or_full(G, n):
    """inverse in the d-basis algebra: need H with G*H = identity operator = sum |d_a><d_a|/C_a."""
    # operator product uses metric; solve via Fraction Gaussian elimination on matrix Gm = G diag(C)
    import copy
    N = n + 1
    Gm = [[G[i][j] * C(n, j) for j in range(N)] for i in range(N)]
    # want H with Gm * Hm = I_op where I_op coefficients = diag(1/C_a): H coefficients satisfy Gm H = diag(1/C)
    Aug = [Gm[i][:] + [Fr(1, C(n, i)) if i == j else Fr(0) for j in range(N)] for i in range(N)]
    for c in range(N):
        piv = next(r for r in range(c, N) if Aug[r][c] != 0)
        Aug[c], Aug[piv] = Aug[piv], Aug[c]
        pv = Aug[c][c]
        Aug[c] = [x / pv for x in Aug[c]]
        for r in range(N):
            if r != c and Aug[r][c] != 0:
                f = Aug[r][c]
                Aug[r] = [x - f * y for x, y in zip(Aug[r], Aug[c])]
    return [row[N:] for row in Aug]


def certificate(n, k, s=Fr(2, 5)):
    Lam, Xi, Rf = maps(n, s)
    N = n + 1
    vv = [[Fr(1) if (a == k and b == k) else Fr(0) for b in range(N)] for a in range(N)]
    G = apply(Lam, vv, n)
    Gi = inv_diag_or_full(G, n)
    # A_p = Lam(|d_p><d_k|),  B_q = Xi(|d_q><d_k|)
    A = [apply(Lam, [[Fr(1) if (a == p and b == k) else Fr(0) for b in range(N)] for a in range(N)], n) for p in range(N)]
    B = [apply(Xi, [[Fr(1) if (a == q and b == k) else Fr(0) for b in range(N)] for a in range(N)], n) for q in range(N)]
    # Form Mform[(p,q),(a,b)] = <d_p (x) d_q | M^Gamma | d_a (x) d_b> = Tr(|d_a><d_b| C_pq) = <d_b|C_pq|d_a>
    #   with C_pq = A_p G^{-1} B_q^T (operator); <d_b|Z|d_a> = sum_{ij} Z_ij <d_b|d_i><d_j|d_a> = C_b Z_ba C_a
    return Lam, Xi, Rf, A, B, Gi


def quad_forms(n, k, X, s=Fr(2, 5)):
    """exact <x|M^Gamma|x> and <x|R|x> for x = sum X[p][q] |d_p>(x)|d_q>  (one charge sector suffices)."""
    Lam, Xi, Rf, A, B, Gi = certificate(n, k, s)
    N = n + 1
    supp = [(p, q) for p in range(N) for q in range(N) if X[p][q] != 0]
    Mx = Fr(0)
    cache = {}
    for (p, q) in supp:
        AG = mul(A[p], Gi, n)
        Bt = [[B[q][j][i] for j in range(N)] for i in range(N)]
        Cpq = mul(AG, Bt, n)
        for (a, b) in supp:
            Mx += X[p][q] * X[a][b] * C(n, b) * Cpq[b][a] * C(n, a)
    Rx = Fr(0)
    for (p, q, a, b), c in Rf.items():
        if X[p][q] and X[a][b]:
            Rx += X[p][q] * X[a][b] * c
    return Mx, Rx


if __name__ == '__main__':
    n = int(sys.argv[1]); k = int(sys.argv[2])
    # float Ritz vector (normalised Dicke basis) from ss_large-style sector solve, then rationalise
    from ss_fast import tensors4
    from scipy.linalg import eigh
    Lam4, Xi4, R4 = tensors4(n, 0.4)
    L = n + 1
    vD = np.zeros(L); vD[k] = 1
    G = np.einsum('xyab,a,b->xy', Lam4, vD, vD); Ginv = np.linalg.inv(G)
    A4 = np.einsum('xyab,b->axy', Lam4, vD); B4 = np.einsum('xyab,b->axy', Xi4, vD)
    MS = np.einsum('pby,qay->pqab', A4 @ Ginv, B4)
    best = None
    for c in range(2 * n + 1):
        idx = [(p, c - p) for p in range(L) if 0 <= c - p <= n]
        P = np.array([i[0] for i in idx]); Q = np.array([i[1] for i in idx])
        Ms = MS[P[:, None], Q[:, None], P[None, :], Q[None, :]]; Ms = 0.5 * (Ms + Ms.T)
        Rs = R4[P[:, None], Q[:, None], P[None, :], Q[None, :]]; Rs = 0.5 * (Rs + Rs.T)
        ev, U = eigh(Ms, Rs)
        if best is None or ev[-1] > best[0]: best = (ev[-1], c, idx, U[:, -1])
    lam, c, idx, u = best
    print(f"float: best sector c={c}, Ritz top {lam:.6f}")
    # normalised -> unnormalised coefficients: |D_p> = |d_p>/sqrt(C_p)
    X = [[Fr(0)] * L for _ in range(L)]
    sc = max(abs(u))
    for (p, q), val in zip(idx, u):
        X[p][q] = Fr(round(1e8 * val / sc / np.sqrt(C(n, p) * C(n, q))), 10 ** 8) if abs(val) > 1e-12 * sc else Fr(0)
    Mx, Rx = quad_forms(n, k, X)
    print(f"EXACT: <x|M^G|x> = {float(Mx):.10e}, <x|R|x> = {float(Rx):.10e}, ratio = {float(Mx / Rx):.8f};  "
          f"<x|(R - M^G)|x> < 0 exactly: {Rx - Mx < 0}")
