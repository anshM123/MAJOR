"""Exact-ish analysis of a point (z,b,a,v): sectors of D=R-T, S_B, per-vertex margins, SC eta_i,
even-sector hypergraph of the four SVD dyads and its fractional chromatic number."""
import numpy as np, itertools
from scipy.optimize import linprog
from sectors import fJ, Hsect


def word(ws):
    v = np.zeros(3 ** len(ws)); v[int(''.join(map(str, ws)), 3)] = 1; return v


def onex(u, w):
    """one-excitation family (Addendum 14 base): z=sum u_i e_i, b=sum w_i h_i, a=sum w_i e_i, v=-sum u_i h_i."""
    n = len(u)
    e = [word([1 if j == i else 0 for j in range(n)]) for i in range(n)]
    h = [word([0 if j == i else 1 for j in range(n)]) for i in range(n)]
    z = sum(u[i] * e[i] for i in range(n)); b = sum(w[i] * h[i] for i in range(n))
    a = sum(w[i] * e[i] for i in range(n)); v = -sum(u[i] * h[i] for i in range(n))
    return z, b, a, v


def trJ(x, y, J, n):
    k = len(J)
    TX = np.moveaxis(x.reshape((3,) * n), list(J), list(range(k))).reshape(3 ** k, -1)
    TY = np.moveaxis(y.reshape((3,) * n), list(J), list(range(k))).reshape(3 ** k, -1)
    return TX.T @ TY.conj()


def embedI(M, j, m):
    """(I_j/3) (x) M where M acts on the m-1 sites other than local index j of an m-site register."""
    T = M.reshape((3,) * (2 * (m - 1)))
    T = np.multiply.outer(np.eye(3) / 3, T)  # axes: rj, cj, rows..., cols...
    rows = list(range(2, 2 + m - 1)); cols = list(range(1 + m, 2 * m))
    rows.insert(j, 0); cols.insert(j, 1)
    return T.transpose(rows + cols).reshape(3 ** m, 3 ** m)


def fracchrom(n, edges):
    """fractional chromatic number of hypergraph on [n] (edges = list of frozensets)."""
    ind = [S for r in range(1, n + 1) for S in itertools.combinations(range(n), r)
           if not any(e <= set(S) for e in edges)]
    A = np.array([[-(1.0 if i in S else 0.0) for S in ind] for i in range(n)])
    res = linprog(np.ones(len(ind)), A_ub=A, b_ub=-np.ones(n), bounds=(0, None), method='highs')
    return res.fun


def analyse(z, b, a, v, n, tol=1e-6, verbose=True):
    A = np.column_stack([z, a]); B = np.column_stack([b, -v])
    HD = Hsect(fJ(A, B, n), n)
    fR = fJ(z[:, None], b[:, None], n); fT = fJ(a[:, None], v[:, None], n)
    SB = sum((-1) ** len(J) * (fR[J] + fT[J]) for J in fR)
    NR = fR[()] + fT[()]
    fC = fJ(A, np.column_stack([b, v]), n)
    S1 = sum(fC[(i,)] for i in range(n)); C2 = fC[()]
    h = np.zeros(n + 1)
    for K, x in HD.items(): h[len(K)] += x
    pen2 = sum(fC[J] for J in fC if len(J) >= 2)
    tri = sum(fR[J] + fT[J] for J in fR if len(J) >= 3)
    out = dict(NR=NR, C2=C2, S1=S1, SB=SB, h=h, pen=pen2 / NR, tri=tri / NR)
    # per-vertex sector margins (TF class): m_i = 3H_i - (3/2) sum_j H_ij
    out['m'] = [3 * HD[(i,)] - 1.5 * sum(HD[tuple(sorted((i, j)))] for j in range(n) if j != i) for i in range(n)]
    # SC: Y_i = sum_j (I_j/3) (x) Tr_ij D, eta_i = top-6 Ky Fan fraction
    eta = []; L = []
    for i in range(n):
        Y = 0
        for j in range(n):
            if j == i: continue
            G = trJ(z, b, (i, j), n) - trJ(a, v, (i, j), n)
            jj = j if j < i else j - 1
            Y = Y + embedI(G, jj, n - 1)
        s2 = np.linalg.svd(Y, compute_uv=False) ** 2
        L.append(s2.sum()); eta.append(s2[:6].sum() / max(s2.sum(), 1e-300))
    out['eta'] = eta; out['L'] = L
    t = 9 * h[2] / 4 if n >= 2 else 0.
    out['SCbudget'] = 2 * SB + sum(Li * (1 / e - 1) for Li, e in zip(L, eta) if Li > 1e-14) - 4 * t / 3
    # even-sector hypergraph of the four SVD dyads
    Qx, Rx = np.linalg.qr(A); Qy, Ry = np.linalg.qr(np.column_stack([b, v]))
    U, s, Vh = np.linalg.svd(Rx @ Ry.conj().T); X = Qx @ U; Yv = Qy @ Vh.conj().T
    edges = set(); maxw = {}
    for p in range(2):
        for q in range(2):
            Hab = Hsect(fJ(np.sqrt(s[p] * s[q]) * X[:, p:p + 1], Yv[:, q:q + 1], n), n)
            for K, x in Hab.items():
                if len(K) >= 2 and len(K) % 2 == 0:
                    maxw[K] = max(maxw.get(K, 0), x)
    for K, x in maxw.items():
        if x > tol * NR: edges.add(frozenset(K))
    out['edges'] = sorted(tuple(sorted(e)) for e in edges)
    out['chif'] = fracchrom(n, list(edges)) if edges else 1.0
    out['s'] = s
    if verbose:
        print(f"  NR {NR:.6f} pen {out['pen']:.1e} tri {out['tri']:.1e} | S1-2NR {(S1-2*NR)/NR:+.3e} q12/NR {(C2-S1/2)/NR:+.4e} q25/C2 {(C2-0.4*S1)/C2:+.4f}"
              f" SB/NR {SB/NR:.5f} h/NR {np.round(h/NR,5)}")
        print(f"  TC margin h1+3h3+(2/3)SB-h2 = {(h[1]+3*(h[3] if n>2 else 0)+2*SB/3-h[2])/NR:+.4e}   per-vertex m_i/NR {np.round(np.array(out['m'])/NR,4)}")
        print(f"  eta {np.round(eta,4)}  SC-budget margin/NR {out['SCbudget']/NR:+.4f}  even-hypergraph |E|={len(edges)} chi_f={out['chif']:.3f}  s={np.round(s,4)}")
    return out
