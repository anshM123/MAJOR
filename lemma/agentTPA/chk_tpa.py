"""agentTPA: step-by-step checks of PROOF.md.   Run from anywhere:  python3 -I chk_tpa.py  (writes to stdout; see chk_tpa.out)
Conventions: tpalib / o1lib (agentO1).  Tags:
 [W1]  one-site explicit decomposition (Lemma 1): K b = x + y, y _|_ b, ||y|| <= t||a^c||, x = A_0 w_0 + A_1 w_1, ||w_E|| <= 1
 [VF]  vector form (Lemma 2): Z = <g|v>, piV_E = <g|N_E|g>, e11 = <g|Hh|g>, sum_E N_E = 1, Hh >= 0
 [TP]  Theorem 1 (one-sided tensor stability): explicit product decompositions of v, membership certificates, P1 for
       entangled chi1 (all t in (0,1]);  [TPO] (O1) version with a half-spectator block (t <= 1/sqrt2)
 [PT]  Ptolemy for the chordal metric ||x^y|| (HS embedding) ; [PI] pair inequality ; [XI] identity for sum Xi ;
 [OP]  operator inequality t L_1 (x) 1 + t 1 (x) (1 - F_R) <= G - 1 ; [EN] Lemma 3 (energy-Ptolemy inequality)
 [S1]  Theorem 2 (one non-anchored site): Z = sum_y (-t)^|y| Z_1(f_y, g_y), budget chain, final P1
 [REF] refutation of TPA / (Pk) / (O1) at t = 1 (m = 2, d = 2): brute-force recomputation of the saved counterexample
"""
import sys, os, itertools
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np
import tpalib as T
import o1lib as L

rng = np.random.default_rng(2026)


def unit(v):
    return v / np.linalg.norm(v)


def rvec(n, real=False):
    v = rng.standard_normal(n) + (0 if real else 1j) * rng.standard_normal(n)
    return unit(v)


def wedge(x, y):          # homogeneous ||x ^ y||
    return np.sqrt(max(np.vdot(x, x).real * np.vdot(y, y).real - abs(np.vdot(x, y)) ** 2, 0.0))


def psqrt(A):
    w, U = np.linalg.eigh((A + A.conj().T) / 2)
    return (U * np.sqrt(np.clip(w, 0, None))) @ U.conj().T


def ppinv_sqrt(A, tol=1e-10):
    w, U = np.linalg.eigh((A + A.conj().T) / 2)
    s = np.array([1 / np.sqrt(x) if x > tol else 0.0 for x in w])
    return (U * s) @ U.conj().T, (U[:, w <= tol])


TS = [0.3, 0.5, 0.6, 2 / 3, 1 / np.sqrt(2), 0.85, 1.0]


# ------------------------------------------------------------------ one-site objects
def site_ops(d, t):
    F = np.zeros((d * d, d * d))
    for i in range(d):
        for j in range(d):
            F[j * d + i, i * d + j] = 1
    I = np.eye(d * d)
    return dict(F=F, Ps=(I + F) / 2, Pa=(I - F) / 2, G=(1 + t) * I - t * F)


def contract1(A2, x):
    """(<x| (x) 1) A2 (|x> (x) 1) for a two-copy operator A2 on C^d (x) C^d (copy1 first)."""
    d = len(x)
    A = A2.reshape(d, d, d, d)
    return np.einsum('i,ikjl,j->kl', x.conj(), A, x)


def one_site_decomp(a, b, c, t):
    """Lemma 1: v = K b = (1+t)<a|b> c - t<a|c> b = x + y,  plus budget certificate (w0, w1)."""
    d = len(a)
    beta = max(2 * t - 1, 0.0)
    v = (1 + t) * np.vdot(a, b) * c - t * np.vdot(a, c) * b
    bb, gg, r = np.vdot(a, b), np.vdot(a, c), np.vdot(b, c)
    if abs(1 - abs(r) ** 2) < 1e-13:
        v1 = np.zeros(d, complex); v2 = np.zeros(d, complex)
    else:
        xc = (bb * r - gg) / (1 - abs(r) ** 2); yc = (bb - gg * np.conj(r)) / (1 - abs(r) ** 2)
        v1 = xc * (b - np.conj(r) * c); v2 = yc * (c - r * b)
    x = bb * c + t * v1
    y = t * v2
    u0 = (1 + abs(bb) ** 2) / 2; u1 = max((1 - abs(bb) ** 2) / 2, 0.0)
    p = 0.5 if t >= 0.5 else t        # split t v1 = (p + beta q) v1,  p = q = 1/2 for t >= 1/2;  p = t, q = 0 for t < 1/2
    q = 0.5 if t >= 0.5 else 0.0
    w0 = (bb * c + np.sqrt(2) * p * v1) / np.sqrt(u0)
    w1 = (np.sqrt(2) * q * v1 / np.sqrt(u1)) if u1 > 1e-14 else np.zeros(d, complex)
    N0 = (np.eye(d) + np.outer(c, c.conj())) / 2; N1 = (np.eye(d) - np.outer(c, c.conj())) / 2
    xrec = np.sqrt(u0) * psqrt(N0) @ w0 + beta * np.sqrt(u1) * psqrt(N1) @ w1
    return dict(v=v, x=x, y=y, w=[w0, w1], u=[u0, u1], N=[N0, N1], xrec=xrec, v1=v1, v2=v2)


# ------------------------------------------------------------------ [W1]
mx = dict(res=0, orth=0, ynorm=-9, w=-9, rec=0)
cnt = 0
for t in TS:
    for d in [2, 3, 4]:
        for k in range(60):
            a, b, c = rvec(d), rvec(d), rvec(d)
            if k % 6 == 1: b = unit(a + 0.1 * rvec(d))
            if k % 6 == 2: c = unit(b + 1e-2 * rvec(d))
            if k % 6 == 3: b = a.copy()
            if k % 6 == 4: c = a.copy()
            D = one_site_decomp(a, b, c, t)
            mx['res'] = max(mx['res'], np.linalg.norm(D['v'] - D['x'] - D['y']))
            mx['orth'] = max(mx['orth'], abs(np.vdot(b, D['y'])))
            mx['ynorm'] = max(mx['ynorm'], np.linalg.norm(D['y']) - t * wedge(a, c))
            mx['w'] = max(mx['w'], max(np.linalg.norm(w) for w in D['w']) - 1)
            mx['rec'] = max(mx['rec'], np.linalg.norm(D['x'] - D['xrec']))
            cnt += 1
print(f"[W1] {cnt} one-site triples (d=2..4, t in {np.round(TS,3).tolist()}): max|v-x-y| = {mx['res']:.1e}, "
      f"max|<b|y>| = {mx['orth']:.1e}, max(||y|| - t||a^c||) = {mx['ynorm']:+.1e}, max(||w_E||-1) = {mx['w']:+.1e}, "
      f"max|x - sum_E A_E w_E| = {mx['rec']:.1e}")


# ------------------------------------------------------------------ vector form objects for a triple on m sites
def two_copy(ops, m, d):
    """site-paired product operator -> operator on copy1 (x) copy2 (each (d,)*m)."""
    D = d ** m
    O = np.array([[1.0 + 0j]])
    for op in ops:
        O = np.kron(O, op)
    perm = [2 * j for j in range(m)] + [2 * j + 1 for j in range(m)]
    O = O.reshape([d] * (4 * m)).transpose(perm + [2 * m + q for q in perm])
    return O.reshape(D * D, D * D)


def contract(A2, x, D):
    A = A2.reshape(D, D, D, D)
    return np.einsum('i,ikjl,j->kl', x.conj(), A, x)


def vector_form(p0, p1, c0, m, d, t):
    D = d ** m
    so = site_ops(d, t)
    G = two_copy([so['G']] * m, m, d)
    v = np.einsum('i,ikjl,j,l->k', p0.conj(), G.reshape(D, D, D, D), p1, c0)
    N = {}; piU = {}
    for E in range(1 << m):
        Pi = two_copy([so['Pa'] if E >> j & 1 else so['Ps'] for j in range(m)], m, d)
        N[E] = contract(Pi, c0, D)
        piU[E] = np.vdot(np.kron(p0, p1), Pi @ np.kron(p0, p1)).real
    Hh = contract(G - np.eye(D * D), p1, D)
    e00 = np.vdot(np.kron(p0, c0), (G - np.eye(D * D)) @ np.kron(p0, c0)).real
    return dict(v=v, N=N, piU=piU, Hh=Hh, e00=e00, G=G)


# ------------------------------------------------------------------ [VF]
mxv = dict(Z=0, pi=0, e=0, sumN=0, Hneg=0)
for t in [2 / 3, 1.0]:
    for (m, d) in [(1, 2), (2, 2), (3, 2), (2, 3)]:
        for k in range(6):
            p0, p1, c0, c1 = [rvec(d ** m) for _ in range(4)]
            VF = vector_form(p0, p1, c0, m, d, t)
            q = T.q_all(*[x.reshape((d,) * m) for x in (p0, p1, c0, c1)], m, d, t)
            mxv['Z'] = max(mxv['Z'], abs(np.vdot(c1, VF['v']) - q['Z']))
            mxv['pi'] = max(mxv['pi'], max(abs(np.vdot(c1, VF['N'][E] @ c1).real - q['piV'][E]) for E in range(1 << m)))
            mxv['e'] = max(mxv['e'], abs(np.vdot(c1, VF['Hh'] @ c1).real - q['e11']))
            mxv['sumN'] = max(mxv['sumN'], np.linalg.norm(sum(VF['N'].values()) - np.eye(d ** m)))
            mxv['Hneg'] = min(mxv['Hneg'], np.linalg.eigvalsh(VF['Hh']).min())
print(f"[VF] Z = <chi1|v>: {mxv['Z']:.1e}; piV_E = <chi1|N_E|chi1>: {mxv['pi']:.1e}; e11 = <chi1|Hh|chi1>: {mxv['e']:.1e}; "
      f"|sum_E N_E - 1| = {mxv['sumN']:.1e}; min eig Hh = {mxv['Hneg']:+.1e}")


# ------------------------------------------------------------------ [TP] Theorem 1 with explicit certificates
def anchored_decomp(z_loc, p1, m, d, t):
    """anchored block (z, p1, z): v = K p1 = sum_x f_x (-t)^|x| |x> (z-adapted basis); y = 0; budget certificate."""
    beta = max(2 * t - 1, 0.0)
    # z-adapted orthonormal bases
    Us = []
    for zj in z_loc:
        M = np.eye(d, dtype=complex); M[:, 0] = zj
        Q, _ = np.linalg.qr(M); Q[:, 0] = zj      # columns: basis with first = z_j
        Q[:, 0] *= 1
        Us.append(Q)
    U = Us[0]
    for Q in Us[1:]:
        U = np.kron(U, Q)
    f = U.conj().T @ p1                          # coefficients in z-basis
    supp = np.array([sum(1 for c in np.base_repr(i, d).zfill(m) if c != '0') for i in range(d ** m)])
    # per-site supp pattern for E-weights
    digs = [[int(c) for c in np.base_repr(i, d).zfill(m)] for i in range(d ** m)]
    v = U @ (f * (-t) ** supp)
    W = {}; piU = {}
    cx = (t / ((1 + beta) / 2)) ** supp
    for E in range(1 << m):
        wE = np.array([2.0 ** (-supp[i]) if all((not (E >> j & 1)) or digs[i][j] != 0 for j in range(m)) else 0.0
                       for i in range(d ** m)])
        piU[E] = np.sum(abs(f) ** 2 * wE)
        W[E] = (U @ (f * (-1.0) ** supp * cx * np.sqrt(wE))) / np.sqrt(piU[E]) if piU[E] > 1e-15 else np.zeros(d ** m, complex)
    return v, W, piU


def block_triple(kind, m, d, t):
    """returns (p0,p1,c0) of a block and its explicit decomposition (x-certificates W_E, y-vector)."""
    if kind == 'site':
        a, b, c = rvec(d), rvec(d), rvec(d)
        Dd = one_site_decomp(a, b, c, t)
        return (a, b, c), dict(W={0: Dd['w'][0], 1: Dd['w'][1]}, y=Dd['y'], x=Dd['x'])
    if kind == 'anch':
        z_loc = [rvec(d) for _ in range(m)]
        z = z_loc[0]
        for zz in z_loc[1:]:
            z = np.kron(z, zz)
        p1 = rvec(d ** m)
        v, W, piU = anchored_decomp(z_loc, p1, m, d, t)
        return (z, p1, z), dict(W=W, y=np.zeros(d ** m, complex), x=v)
    raise ValueError


def tensor_certificate(blocks, t, d):
    """blocks: list of (triple, cert, msize).  Build v, x, y and the per-E budget certificates of the product."""
    beta = max(2 * t - 1, 0.0)
    nb = len(blocks)
    xs = [b[1]['x'] for b in blocks]; ys = [b[1]['y'] for b in blocks]
    def kronl(vs):
        out = np.array([1.0 + 0j])
        for v in vs:
            out = np.kron(out, v)
        return out
    v = kronl([x + y for x, y in zip(xs, ys)])
    X = kronl(xs)
    Ys = {}
    for S in range(1, 1 << nb):
        Ys[S] = kronl([ys[i] if S >> i & 1 else xs[i] for i in range(nb)])
    # budget certificates: E = tuple of block patterns
    Wprod = {}
    for Es in itertools.product(*[list(b[1]['W'].keys()) for b in blocks]):
        Wprod[Es] = kronl([b[1]['W'][e] for b, e in zip(blocks, Es)])
    return v, X, Ys, Wprod


mt = dict(rec=0, Wn=-9, Xrec=0, Ycert=-9, P1=-9, xn=-9, ncase=0)
for t in TS:
    for layout in [('site', 'site'), ('site', 'site', 'site'), ('site', 'anch2'), ('anch2', 'site', 'site'), ('site', 'anch1', 'site'),
                   ('site', 'site', 'site', 'site')]:
        for d in [2, 3]:
            if d == 3 and len(layout) > 2:
                continue
            blocks = []
            for kind in layout:
                if kind == 'site':
                    tr, ce = block_triple('site', 1, d, t); blocks.append((tr, ce, 1))
                else:
                    mm = int(kind[-1]); tr, ce = block_triple('anch', mm, d, t); blocks.append((tr, ce, mm))
            m = sum(b[2] for b in blocks)
            kr = lambda i: (lambda vs: __import__('functools').reduce(np.kron, vs))([b[0][i] for b in blocks])
            p0, p1, c0 = kr(0), kr(1), kr(2)
            VF = vector_form(p0, p1, c0, m, d, t)
            v, X, Ys, Wprod = tensor_certificate(blocks, t, d)
            mt['rec'] = max(mt['rec'], np.linalg.norm(VF['v'] - X - sum(Ys.values())))
            mt['Wn'] = max(mt['Wn'], max(np.linalg.norm(w) for w in Wprod.values()) - 1)
            for b in blocks:
                mt['xn'] = max(mt['xn'], np.linalg.norm(b[1]['x']) - 1)
            # recombine X from certificates: E (global bitmask over sites) <-> block patterns
            beta = max(2 * t - 1, 0.0)
            Xrec = np.zeros_like(X)
            for Es, w in Wprod.items():
                # global E bitmask: concatenate block patterns (site order = block order)
                bits = [];
                for b, e in zip(blocks, Es):
                    bits += [(e >> j) & 1 for j in range(b[2])]
                E = sum(bit << j for j, bit in enumerate(bits))
                Xrec = Xrec + beta ** sum(bits) * np.sqrt(VF['piU'][E]) * psqrt(VF['N'][E]) @ w
            mt['Xrec'] = max(mt['Xrec'], np.linalg.norm(Xrec - X))
            # energy certificate: Y in sqrt(e00) Hh^{1/2} Ball  <=>  ||Hh^{+1/2} Y|| <= sqrt(e00) and Y in range
            Hi, ker = ppinv_sqrt(VF['Hh'])
            Y = sum(Ys.values())
            yin = np.linalg.norm(ker.conj().T @ Y) if ker.size else 0.0
            mt['Ycert'] = max(mt['Ycert'], np.linalg.norm(Hi @ Y) - np.sqrt(VF['e00']) + yin)
            # P1 for entangled chi1
            for _ in range(5):
                c1 = rvec(d ** m)
                q = T.q_all(*[x.reshape((d,) * m) for x in (p0, p1, c0, c1)], m, d, t)
                mt['P1'] = max(mt['P1'], float(q['P1']))
            mt['ncase'] += 1
print(f"[TP] {mt['ncase']} product triples (blocks: one-site / anchored, m <= 4), t-grid: |v - X - sum_S Y_S| = {mt['rec']:.1e}; "
      f"max ||x_b|| - 1 = {mt['xn']:+.1e}; budget certificate: max||W_E||-1 = {mt['Wn']:+.1e}, |X - sum_E A_E W_E| = {mt['Xrec']:.1e}; "
      f"energy certificate: max(||Hh^(+1/2) Y|| - sqrt(e00)) = {mt['Ycert']:+.1e}; (P1) with random entangled chi1: max gap {mt['P1']:+.2e}")

# [TPO] (O1) for (phi, phi, chi0) (x) (P-triple), chi1 entangled across the cut, t <= 1/sqrt2
mo = -9; no = 0
for t in [0.5, 2 / 3, 1 / np.sqrt(2)]:
    for (m1, m2, d) in [(1, 1, 2), (2, 1, 2), (1, 2, 2), (2, 2, 2), (1, 1, 3)]:
        for k in range(8):
            ph = rvec(d ** m1); c0a = rvec(d ** m1)
            if m2 == 1:
                a, b, c = rvec(d), rvec(d), rvec(d)
            else:
                z = np.kron(rvec(d), rvec(d)); a, b, c = z, rvec(d ** 2), z
            p0, p1, c0 = np.kron(ph, a), np.kron(ph, b), np.kron(c0a, c)
            m = m1 + m2
            for _ in range(4):
                c1 = rvec(d ** m)
                q = T.q_all(*[x.reshape((d,) * m) for x in (p0, p1, c0, c1)], m, d, t)
                mo = max(mo, float(q['O1'])); no += 1
print(f"[TPO] (O1) on (half-spectator triple) (x) (one-site / anchored triple), chi1 random entangled: {no} cases, max gap {mo:+.2e}")


# ------------------------------------------------------------------ [PT] [PI] [XI] [OP] [EN]
mp = -9; mpi = -9; mhs = 0
for d in [2, 3, 4, 6]:
    for k in range(400):
        P, Q, R, S = [rvec(d) * (rng.uniform(0.2, 2) if k % 2 else 1) for _ in range(4)]
        if k % 7 == 3: R = P + 0.01 * rvec(d)
        lhs = wedge(P, R) * wedge(Q, S)
        mp = max(mp, lhs - wedge(P, Q) * wedge(R, S) - wedge(P, S) * wedge(Q, R))
        Xi = (np.vdot(P, P) * np.vdot(S, S) + np.vdot(Q, Q) * np.vdot(R, R) - 2 * (np.vdot(P, Q) * np.vdot(S, R))).real
        mpi = max(mpi, lhs - 0.5 * (wedge(P, S) ** 2 + wedge(Q, R) ** 2) - 0.5 * Xi)
        p, q2 = unit(P), unit(Q)
        mhs = max(mhs, abs(np.linalg.norm(np.outer(p, p.conj()) - np.outer(q2, q2.conj())) / np.sqrt(2) - wedge(p, q2)))
print(f"[PT] chordal metric = HS distance/sqrt2 (embedding x -> |x><x|): {mhs:.1e};  Ptolemy max(lhs - rhs) over 1600 4-tuples "
      f"(d = 2,3,4,6, unnormalised) = {mp:+.1e}")
print(f"[PI] pair inequality ||P^R|| ||Q^S|| <= (||P^S||^2 + ||Q^R||^2 + Xi)/2,  Xi = ||P(x)S - Q(x)R||^2: max(lhs-rhs) = {mpi:+.1e}")


def en_quants(f, g, d1, dR, t, m):
    """f, g in C^{d1} (x) C^{dR} (site 1 first).  returns sum_y wedge(f_y,g_y), W, Xterm, e(f,g)."""
    F = f.reshape(d1, dR); Gm = g.reshape(d1, dR)
    s = sum(wedge(F[:, y], Gm[:, y]) for y in range(dR))
    W = sum(wedge(F[:, y], Gm[:, z]) ** 2 for y in range(dR) for z in range(dR))
    A = F.T @ F.conj(); B = Gm.T @ Gm.conj()            # A_yz = <f_z|f_y> ... any consistent choice
    Xi_half = sum(np.linalg.norm(F[:, y]) ** 2 * np.linalg.norm(Gm[:, z]) ** 2 - (np.vdot(F[:, y], F[:, z]) * np.vdot(Gm[:, z], Gm[:, y])).real
                  for y in range(dR) for z in range(dR))
    return s, W, Xi_half


mxi = 0; mop = -9; men = -9; ncs = 0
for t in TS:
    for (m, d) in [(2, 2), (3, 2), (4, 2), (2, 3), (3, 3)]:
        D = d ** m; dR = d ** (m - 1)
        so = site_ops(d, t)
        G = two_copy([so['G']] * m, m, d)
        L1 = two_copy([2 * so['Pa']] + [np.eye(d * d)] * (m - 1), m, d)
        FR = two_copy([np.eye(d * d)] + [so['F']] * (m - 1), m, d)
        Op = G - np.eye(D * D) - t * L1 - t * (np.eye(D * D) - FR)
        mop = max(mop, -np.linalg.eigvalsh(Op).min())
        for k in range(12):
            f, g = rvec(D), rvec(D)
            if k % 4 == 1: g = unit(f + 0.2 * rvec(D))
            if k % 4 == 2:    # product-with-same-R
                r = rvec(dR); f = np.kron(rvec(d), r); g = np.kron(rvec(d), r)
            if k % 4 == 3:    # Bell-type swap example
                f = np.zeros(D, complex); g = np.zeros(D, complex)
                f[0] = 1; f[dR + 1] = 1; g[1] = 1; g[dR] = 1; f = unit(f); g = unit(g)
            s, W, Xh = en_quants(f, g, d, dR, t, m)
            e = np.vdot(np.kron(f, g), (G - np.eye(D * D)) @ np.kron(f, g)).real
            Wop = np.vdot(np.kron(f, g), L1 @ np.kron(f, g)).real
            Xop = np.vdot(np.kron(f, g), (np.eye(D * D) - FR) @ np.kron(f, g)).real
            mxi = max(mxi, abs(W - Wop), abs(Xh - Xop))
            men = max(men, t * s ** 2 - e)
            ncs += 1
print(f"[XI] sum_(y,z)||f_y^g_z||^2 = <fg|L_1|fg> and (1/2)sum_(y!=z)Xi_yz = <fg|1-F_R|fg>: max dev {mxi:.1e}")
print(f"[OP] min eig of (G - 1) - t L_1 - t(1 - F_R) >= 0: max(-min eig) = {mop:+.1e}  (m = 2..4 d = 2; m = 2,3 d = 3; t-grid)")
print(f"[EN] Lemma 3  t (sum_y ||f_y ^ g_y||)^2 <= e(f,g): {ncs} pairs, max(lhs - rhs) = {men:+.2e}")


# ------------------------------------------------------------------ [S1] Theorem 2
ms = dict(Z=0, chain=-9, P1=-9, B=-9, n=0)
for t in TS:
    beta = max(2 * t - 1, 0.0)
    for (m, d) in [(2, 2), (3, 2), (4, 2), (2, 3), (3, 3)]:
        for k in range(10):
            a, c = rvec(d), rvec(d)
            z_loc = [rvec(d) for _ in range(m - 1)]
            z = z_loc[0]
            for zz in z_loc[1:]:
                z = np.kron(z, zz)
            p0, c0 = np.kron(a, z), np.kron(c, z)
            f, g = rvec(d ** m), rvec(d ** m)
            if k % 3 == 1: g = unit(f + 0.3 * rvec(d ** m))
            if k % 3 == 2: f = unit(p0 + 0.3 * rvec(d ** m)); g = unit(c0 + 0.3 * rvec(d ** m))
            q = T.q_all(*[x.reshape((d,) * m) for x in (p0, f, c0, g)], m, d, t)
            # z-adapted basis on R
            Us = []
            for zj in z_loc:
                M = np.eye(d, dtype=complex); M[:, 0] = zj; Qm, _ = np.linalg.qr(M); Qm[:, 0] = zj; Us.append(Qm)
            U = Us[0]
            for Qm in Us[1:]:
                U = np.kron(U, Qm)
            Fm = (np.kron(np.eye(d), U.conj().T) @ f).reshape(d, -1); Gm = (np.kron(np.eye(d), U.conj().T) @ g).reshape(d, -1)
            supp = np.array([sum(1 for ch in np.base_repr(i, d).zfill(m - 1) if ch != '0') for i in range(d ** (m - 1))])
            Z1 = lambda b, h: (1 + t) * np.vdot(a, b) * np.vdot(h, c) - t * np.vdot(a, c) * np.vdot(h, b)
            Zs = sum((-t) ** supp[y] * Z1(Fm[:, y], Gm[:, y]) for y in range(len(supp)))
            ms['Z'] = max(ms['Z'], abs(Zs - q['Z']))
            # per-y Prop 1 bound (homogeneous) and budget chain
            tot_b = 0.0; tot_w = 0.0
            for y in range(len(supp)):
                b, h = Fm[:, y], Gm[:, y]
                nb, nh = np.linalg.norm(b), np.linalg.norm(h)
                if nb < 1e-14 or nh < 1e-14:
                    continue
                u = abs(np.vdot(a, b)) / nb; vv = abs(np.vdot(c, h)) / nh
                sig = 0.5 * np.sqrt((1 + u * u) * (1 + vv * vv)) * nb * nh
                al = 0.5 * wedge(a, b) * wedge(c, h)
                tot_b += t ** supp[y] * (sig + beta * al)
                tot_w += t ** supp[y] * wedge(b, h)
                ms['chain'] = max(ms['chain'], abs(Z1(b, h)) - (sig + beta * al + t * wedge(a, c) * wedge(b, h)))
            ms['B'] = max(ms['B'], tot_b - float(q['Bp']))
            ee = np.sqrt(max(float(q['e00']), 0) * max(float(q['e11']), 0))
            ms['P1'] = max(ms['P1'], float(q['absZ']) - tot_b - t * wedge(a, c) * tot_w,   # intermediate <= ...
                           tot_b + t * wedge(a, c) * tot_w - float(q['Bp']) - ee)
            ms['n'] += 1
print(f"[S1] {ms['n']} quadruples (phi0 = a(x)z, chi0 = c(x)z, phi1, chi1 random/near): Z = sum_y (-t)^|y| Z_1(f_y,g_y): {ms['Z']:.1e}; "
      f"per-y Prop 1: max(|Z_1| - bound) = {ms['chain']:+.1e}; budget chain sum_y t^|y|(sigma+beta alpha) - B' = {ms['B']:+.1e}; "
      f"final chain max = {ms['P1']:+.2e} (<= 0)")


# ------------------------------------------------------------------ [REF]
X = np.load(os.path.join(HERE, 'cx_P1_tpa_m2_d2_t1.000.npy'))
p0, p1, c0, c1 = X
sv = [np.linalg.svd(v.reshape(2, 2), compute_uv=False) for v in X]
for t in [1.0, 0.99, 0.985]:
    b = L.brute(p0, p1, c0, c1, 2, 2, t)
    beta = max(2 * t - 1, 0)
    Bp = sum(beta ** bin(E).count('1') * np.sqrt(max(b['piU'][E], 0) * max(b['piV'][E], 0)) for E in range(4))
    ee = np.sqrt(b['e00'] * b['e11'])
    print(f"[REF] t = {t}: brute force |Z| = {abs(b['Z']):.6f}, B' = {Bp:.6f}, B_t = {b['B']:.6f}, sqrt(e00 e11) = {ee:.6f}; "
          f"P1 gap = {abs(b['Z']) - Bp - ee:+.3e}, Pk gap = {abs(b['Z']) - Bp - ee / t:+.3e}, O1 gap = {t * abs(b['Z']) - t * b['B'] - ee:+.3e}")
print(f"[REF] Schmidt coefficients of phi0, phi1, chi0, chi1: {[np.round(s, 4).tolist() for s in sv]}")
# rounded (4 decimals) explicit counterexample, canonical real form
R = np.load(os.path.join(HERE, 'cx_exact_t1.npy')) if os.path.exists(os.path.join(HERE, 'cx_exact_t1.npy')) else None
if R is not None:
    p0, p1, c0, c1 = [unit(v) for v in R]
    b = L.brute(p0, p1, c0, c1, 2, 2, 1.0)
    Bp = sum(np.sqrt(max(b['piU'][E], 0) * max(b['piV'][E], 0)) for E in range(4))
    print(f"[REF] explicit real counterexample (cx_exact_t1.npy, see PROOF.md): t = 1 P1 = Pk = O1 gap = "
          f"{abs(b['Z']) - Bp - np.sqrt(b['e00'] * b['e11']):+.4e}")
