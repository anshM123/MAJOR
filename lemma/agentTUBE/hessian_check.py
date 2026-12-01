"""Task 1: verify the uniform normal Hessian (H).

Second variation of F = q - mu ||C||^2 along rank-2 curves C(t) = C0 + tL + t^2 L2 + ...
with velocity L (zero perp-perp block) is

    Q2(L) = <L, K L> + 2 Re <G, sqrt2 L_{perp,S} L_{S,perp}>,   K = W^{(x)n} - mu,  G = K C0.

We build Q2 as a real quadratic form on the real tangent space of the rank-2 manifold,
restrict to the normal space of the equality cone, and diagonalise (in units of mu).
Then we check along random normal rank-2 curves (exact chart) that
(R/mu - 1)/d^2 -> Q2(N)/(mu ||N||^2) >= 4/3.
"""
import sys
import numpy as np
import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from tube_core import *


def real_basis(n):
    D = 3 ** n
    S = S_indices(n)
    Pp = perp_indices(n)
    pos = []
    for a in S:
        for b in S:
            pos.append((a, b, 'SS'))
    for a in S:
        for b in Pp:
            pos.append((a, b, 'SP'))
    for a in Pp:
        for b in S:
            pos.append((a, b, 'PS'))
    basis = []
    for (a, b, typ) in pos:
        for ph in (1.0, 1j):
            basis.append((a, b, typ, ph))
    return basis


def hessian(n):
    D = 3 ** n
    m = mu(n)
    basis = real_basis(n)
    N = len(basis)
    Gm = G_diag(n)
    gdiag = np.real(np.diag(Gm))
    # <L, K L> part
    Ms = np.zeros((N, D * D), complex)
    KMs = np.zeros((N, D * D), complex)
    for k, (a, b, typ, ph) in enumerate(basis):
        M = np.zeros((D, D), complex)
        M[a, b] = ph
        Ms[k] = M.ravel()
        KMs[k] = (apply_W(M, n) - m * M).ravel()
    H = np.real(Ms.conj() @ KMs.T)
    H = (H + H.T) / 2
    # curvature part: 2 Re <G, sqrt2 L_PS L_SP> = 2 sqrt2 Re sum_y g_y sum_x L[y,x] L[x,y]
    # (G real diagonal).  theta^T Hc theta with Hc_kl = sqrt2 Re(g_y c_k c_l) for k=(y,x,PS), l=(x,y,SP)
    lookup = {}
    for k, (a, b, typ, ph) in enumerate(basis):
        lookup[(a, b, ph)] = k
    for k, (a, b, typ, ph) in enumerate(basis):
        if typ != 'PS':
            continue
        y, x = a, b
        for ph2 in (1.0, 1j):
            l = lookup[(x, y, ph2)]
            val = np.sqrt(2) * np.real(gdiag[y] * ph * ph2)
            H[k, l] += val
            H[l, k] += val
    return H, Ms, basis


def tangent_real(n, Ms):
    """Real coordinates of the cone tangent space (real span of T and iT)."""
    T = tangent_basis(n)
    vecs = []
    for M in T:
        Mv = M.ravel()
        # coordinates: theta_k = Re <basis_k, Mv>
        vecs.append(np.real(Ms.conj() @ Mv))
    Tm = np.array(vecs).T
    Q, _ = np.linalg.qr(Tm)
    return Q


def main(n):
    m = mu(n)
    H, Ms, basis = hessian(n)
    Tq = tangent_real(n, Ms)
    N = H.shape[0]
    Pn = np.eye(N) - Tq @ Tq.T
    # normal-space basis
    w, V = np.linalg.eigh(Pn)
    Nb = V[:, w > 0.5]
    Hn = Nb.T @ H @ Nb / m
    ev = np.linalg.eigvalsh(Hn)
    # Hessian of F in direction theta: F ~ t^2 theta^T H theta ; coefficient of d^2 = ev
    print(f"n={n}: real tangent dim of rank-2 manifold = {N}, cone tangent dim = {Tq.shape[1]}, normal dim = {Nb.shape[1]}")
    print(f"  min normal coefficient Q2/(mu|N|^2) = {ev.min():.12f}   (4/3 = {4/3:.12f})")
    # tangent block: should vanish
    Ht = Tq.T @ H @ Tq / m
    print(f"  max |Q2| on cone tangent = {np.abs(Ht).max():.2e};  max |cross tangent-normal| = {np.abs(Tq.T @ H @ Nb / m).max():.2e}")
    vals, counts = np.unique(np.round(ev, 8), return_counts=True)
    print("  distinct normal eigenvalues (coefficient units) : multiplicity")
    for v, c in zip(vals, counts):
        print(f"     {v:14.8f} : {c}")
    # predicted mode list
    pred = set()
    for k in range(0, n):
        a, b = (5 / 3) ** k, (2 / 3) ** k
        for x in (a - 1 + b, a - 1 - b, 5 * a - 1 + b, 5 * a - 1 - b, 5 * a - 1 + 4 * b, 5 * a - 1 - 4 * b):
            pred.add(round(x, 8))
    print("  predicted a_k-type values present? ", sorted(v for v in vals if round(v, 8) in pred or round(v / 2, 8) in pred))
    return H, Nb, ev


def curve_check(n, H, Nb, ntrials=5, seed=0):
    """Random normal directions: compare exact (R/mu-1)/d^2 along the polynomial chart."""
    rng = np.random.default_rng(seed)
    m = mu(n)
    basis = real_basis(n)
    D = 3 ** n
    S = S_indices(n)
    Pp = perp_indices(n)
    pos = {(a, b): i for i, (a, b, typ, ph) in enumerate(basis[::2])}
    for tr in range(ntrials):
        th = Nb @ rng.standard_normal(Nb.shape[1])
        th /= np.linalg.norm(th)
        L = np.zeros((D, D), complex)
        for k, (a, b, typ, ph) in enumerate(basis):
            L[a, b] += th[k] * ph
        A = L[np.ix_(S, S)]
        B = L[np.ix_(S, Pp)]
        E = np.sqrt(2) * L[np.ix_(Pp, S)]
        pred = th @ H @ th / m
        out = []
        for t in (1e-2, 3e-3, 1e-3):
            C = chart_poly(A, B, E, n, t)
            Cn = C / np.linalg.norm(C)
            # distance upper bound via C0 slice: rho^2 = 1 - |<C0,Cn>|^2 ; to leading order d = t|N|
            Rm = R(C, n) / m - 1
            out.append(Rm / t ** 2)
        print(f"  trial {tr}: Q2/mu = {pred:.6f};  (R/mu-1)/t^2 at t=1e-2,3e-3,1e-3: " + ", ".join(f"{x:.6f}" for x in out))


if __name__ == "__main__":
    for n in [int(a) for a in sys.argv[1:]] or [2, 3, 4]:
        H, Nb, ev = main(n)
        curve_check(n, H, Nb, ntrials=3)
