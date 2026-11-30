"""Generic copy-symmetrised block diagonalisation for a per-site algebra spanned by K operators d_0..d_{K-1} on
(C^3)^{(x)3} whose irreps have dimension 1 or 2.

Given moments m(tau) = Tr[Y (x)_nu d_{tau_nu}] of a product-twirled PSD object Y (copy-symmetrised: depends on counts
n of the K types), the twirl W = sum_tau c(tau) (x) d_{tau_nu}, c = (g^{-1})^{(x)N} m, has block images
(x)_nu L_lam(m_nu) with L_lam(e_k) = sum_d rho_lam(d) (g^{-1})_{d k}.  Copy symmetry + GL(2) Schur-Weyl gives the
PSD blocks as polynomial coefficient extractions (same scheme as rep3.py / gramsdp.py).
"""
import itertools
from math import comb, factorial
import numpy as np
from polys import Mono


def irreps(ops, cartan):
    """ops: list of K matrices (27x27) spanning a *-algebra; cartan: Hermitian generator commuting with the algebra
    (generic Cartan element of the commutant).  Returns list of (dimV, [rho(d_k)]) and the Gram g[d', d] = Tr(d d')."""
    K = len(ops)
    rng = np.random.default_rng(7)
    # centre of the algebra: elements sum a_k d_k commuting with all d_j
    A = np.array([o.flatten() for o in ops]).T
    rows = []
    for j in range(K):
        rows.append(np.array([(ops[k] @ ops[j] - ops[j] @ ops[k]).flatten() for k in range(K)]).T)
    Mc = np.vstack(rows)
    u, s, vh = np.linalg.svd(Mc)
    null = vh[(s > 1e-9).sum():]
    Zc = sum((rng.standard_normal() + 1j * rng.standard_normal()) * sum(c[k] * ops[k] for k in range(K)) for c in null)
    ev, vec = np.linalg.eig(Zc)
    groups = []
    for i, e in enumerate(ev):
        for gg in groups:
            if abs(ev[gg[0]] - e) < 1e-6:
                gg.append(i); break
        else:
            groups.append([i])
    out = []
    for gg in groups:
        V, _ = np.linalg.qr(vec[:, gg])
        P = V @ V.conj().T
        # highest weight space of the Cartan element inside the isotypic component
        Hc = V.conj().T @ cartan @ V
        e2, w2 = np.linalg.eigh((Hc + Hc.conj().T) / 2)
        top = e2[-1]
        sel = [i for i in range(len(e2)) if abs(e2[i] - top) < 1e-6]
        B = V @ w2[:, sel]
        dlam = len(sel)
        dimV = len(gg) // dlam
        rho = [B.conj().T @ o @ B for o in ops]
        # check invariance
        for o in ops:
            assert np.linalg.norm(o @ B - B @ (B.conj().T @ o @ B)) < 1e-8
        out.append((dimV, rho))
    g = np.array([[np.trace(ops[j] @ ops[k]) for k in range(K)] for j in range(K)])
    assert sum(dV * len(r[0]) for dV, r in out) == ops[0].shape[0]
    return out, g


def site_maps(ops, cartan):
    irr, g = irreps(ops, cartan)
    gi = np.linalg.inv(g)  # c = gi @ m  with m_j = sum_k c_k Tr(d_k d_j) = (g^T c)_j ; g symmetric in (j,k)? use g^T
    gi = np.linalg.inv(g.T)
    K = len(ops)
    maps = []
    for dimV, rho in irr:
        L = [sum(rho[d] * gi[d, k] for d in range(K)) for k in range(K)]
        maps.append((dimV, L))
    return maps


def sym_blocks(N, maps, K):
    """maps: list of (dimV, [L(e_k)] (s x s, s in {1,2})).  Returns list of (mult, C[s,s,M], info), M = #counts."""
    P = Mono(N, nv=K)
    M = P.size(N)
    one_d = [(dV, P.linear([L[k][0, 0] for k in range(K)])) for dV, L in maps if L[0].shape[0] == 1]
    two_d = [(dV, L) for dV, L in maps if L[0].shape[0] == 2]
    assert len(two_d) <= 1
    def pows(L):
        out = [P.one()]
        for k in range(1, N + 1):
            out.append(P.mul(out[-1], k - 1, L, 1))
        return out
    sp = [pows(L) for _, L in one_d]
    blocks = []
    if two_d:
        dV2, L2 = two_d[0]
        Xe = {(r, c): P.linear([L2[k][r, c] for k in range(K)]) for r in range(2) for c in range(2)}
        Xp = {key: pows(L) for key, L in Xe.items()}
        det = P.mul(Xe[(0, 0)], 1, Xe[(1, 1)], 1) - P.mul(Xe[(0, 1)], 1, Xe[(1, 0)], 1)
        detp = [P.one()]
        for k in range(1, N // 2 + 1):
            detp.append(P.mul(detp[-1], 2 * (k - 1), det, 2))
        k2range = range(N + 1)
    else:
        k2range = [0]
    n1 = len(one_d)
    for k2 in k2range:
        Rs = []
        for i in range(k2 // 2 + 1):
            m = k2 - 2 * i
            Rm = np.zeros((m + 1, m + 1, P.size(k2)), complex)
            for rp in range(m + 1):
                for r in range(m + 1):
                    if k2 == 0:
                        Rm[0, 0] = P.one(); continue
                    acc = np.zeros(P.size(m), complex)
                    for u in range(0, min(m - r, rp) + 1):
                        v = rp - u
                        if v > r:
                            continue
                        t1 = P.mul(Xp[(0, 0)][m - r - u], m - r - u, Xp[(1, 0)][u], u)
                        t2 = P.mul(Xp[(0, 1)][r - v], r - v, Xp[(1, 1)][v], v)
                        acc += comb(m - r, u) * comb(r, v) * P.mul(t1, m - r, t2, r)
                    acc = acc * np.sqrt(comb(m, r) / comb(m, rp))
                    Rm[rp, r] = P.mul(acc, m, detp[i], 2 * i)
            mult_i = comb(k2, i) - (comb(k2, i - 1) if i > 0 else 0)
            Rs.append((m, mult_i, Rm))
        rest = N - k2
        for ks in itertools.product(range(rest + 1), repeat=n1):
            if sum(ks) != rest:
                continue
            Sp = P.one(); d = 0
            for j, kj in enumerate(ks):
                Sp = P.mul(Sp, d, sp[j][kj], kj); d += kj
            assign = factorial(N) // (factorial(k2) * np.prod([factorial(x) for x in ks]))
            extra = np.prod([float(one_d[j][0]) ** ks[j] for j in range(n1)]) * (float(two_d[0][0]) ** k2 if two_d else 1)
            for (m, mult_i, Rm) in Rs:
                C = np.zeros((m + 1, m + 1, M), complex)
                for rp in range(m + 1):
                    for r in range(m + 1):
                        C[rp, r] = P.mul(Rm[rp, r], k2, Sp, rest)
                blocks.append((assign * mult_i * extra, C, (k2,) + tuple(ks) + (m,)))
    return P, blocks
