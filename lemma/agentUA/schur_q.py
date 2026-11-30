"""Exact S_n-symmetric reduction of the anchor pencil (M_v^Gamma, R^{(x)n}) for qubit (letters {0,1}) symmetric v.
Identity (real v):  <u| M^Gamma(X) |w> = Tr( X  A_u G^{-1} B_w^T ),
   A_u = Lam^{(x)n}(u v^T),  Lam(Z) = Tr(Z) I - s Z ;   B_w = Xi^{(x)n}(w v^T),  Xi(Z) = Z^T - s Z ;  G = A_v.
Symmetric doubled vectors = S_n-commutant A = (+)_j End(V_j) (x) 1_{S_j};  orthonormal basis e_{j,a,b} = sum_beta |j a beta><j b beta| / sqrt(dS_j).
"""
import numpy as np, itertools, time
from math import comb

def apply_site_maps(Z, f, n, d=2):
    """apply 1-site superoperator f (acting on d x d matrices, given as d^2 x d^2 matrix on vec) to every site of Z (d^n x d^n)."""
    T = Z.reshape((d,) * (2 * n))
    m = f.reshape(d, d, d, d)
    for t in range(n):
        T = np.tensordot(m, T, axes=([2, 3], [t, n + t]))
        T = np.moveaxis(T, [0, 1], [t, n + t])
    return T.reshape(d ** n, d ** n)

def superops(s, d=2):
    I = np.eye(d * d)
    Om = np.eye(d).ravel()
    F = np.zeros((d * d, d * d))
    for i in range(d):
        for j in range(d):
            F[i * d + j, j * d + i] = 1
    Lam = np.outer(Om, Om) - s * I         # Z -> Tr(Z) I - s Z
    Xi = F - s * I                          # Z -> Z^T - s Z
    Rs = I - s * F                          # R: Z -> Z - s Z^T
    a = 0.5 * (1 / np.sqrt(1 - s) + 1 / np.sqrt(1 + s)); b = 0.5 * (1 / np.sqrt(1 - s) - 1 / np.sqrt(1 + s))
    return Lam, Xi, Rs

def schur_basis(n):
    """qubit Schur basis: dict j2 -> array U of shape (2^n, 2j+1, dS) (j2 = 2j); m = j - a, a = number of lowerings."""
    N = 2 ** n
    ones = np.array([bin(x).count('1') for x in range(N)])
    # S_- : flips a 0 to 1  (|0> has S_z=+1/2)
    def Sminus(x):
        y = np.zeros_like(x)
        for t in range(n):
            bit = 1 << t
            src = np.nonzero((np.arange(N) & bit) == 0)[0]
            y[src | bit] += x[src]
        return y
    def Splus_matrix(k):  # maps weight space with k ones -> k-1 ones
        rows = np.nonzero(ones == k - 1)[0]; cols = np.nonzero(ones == k)[0]
        ri = {r: i for i, r in enumerate(rows)}
        S = np.zeros((len(rows), len(cols)))
        for c_i, c in enumerate(cols):
            for t in range(n):
                if c >> t & 1:
                    S[ri[c ^ (1 << t)], c_i] += 1
        return cols, S
    out = {}
    for k in range(0, n // 2 + 1):
        j2 = n - 2 * k
        cols, S = Splus_matrix(k) if k > 0 else (np.nonzero(ones == 0)[0], np.zeros((0, 1)))
        if k == 0:
            H = np.ones((1, 1))
        else:
            u, sv, vt = np.linalg.svd(S)
            r = int((sv > 1e-9).sum())
            H = vt[r:].T
        dS = H.shape[1]
        U = np.zeros((N, j2 + 1, dS))
        X = np.zeros((N, dS)); X[cols] = H
        U[:, 0, :] = X
        jj = j2 / 2
        for a in range(1, j2 + 1):
            m = jj - (a - 1)
            X = np.stack([Sminus(X[:, b]) for b in range(dS)], 1) / np.sqrt((jj + m) * (jj - m + 1))
            U[:, a, :] = X
        out[j2] = U
    return out

_RCACHE = {}

def restricted_R(SB, js, idx, pos, n, s, Rs):
    """matrix of R^{(x)n} on the orthonormal basis e_{j,a,b} of A, via <e_{jab}|Z> = sqrt(dS_j) <j a b0|Z|j b b0> for Z in A."""
    N = 2 ** n
    U0 = np.concatenate([SB[j2][:, :, 0] for j2 in js], 1)     # columns (j2, a) with beta0
    o0 = {}; o = 0
    for j2 in js:
        o0[j2] = o; o += j2 + 1
    D = len(idx)
    RR = np.zeros((D, D))
    for col, (j2p, ap, bp) in enumerate(idx):
        U = SB[j2p]; dSp = U.shape[2]
        E = U[:, ap, :] @ U[:, bp, :].T / np.sqrt(dSp)
        RE = apply_site_maps(E, Rs, n)
        Bk = U0.T @ RE @ U0
        for j2 in js:
            sq = np.sqrt(SB[j2].shape[2]); oo = o0[j2]
            for a in range(j2 + 1):
                for b in range(j2 + 1):
                    RR[pos[(j2, a, b)], col] = sq * Bk[oo + a, oo + b]
    return 0.5 * (RR + RR.T)

class SymReduced:
    def __init__(self, v, s, n, verbose=False):
        t0 = time.time()
        self.n, self.s = n, s
        N = 2 ** n
        v = v / np.linalg.norm(v)
        self.v = v
        cplx = np.iscomplexobj(v)
        dt = complex if cplx else float
        Lam, Xi, Rs = superops(s, 2)
        SB = schur_basis(n)
        self.SB = SB
        js = sorted(SB.keys(), reverse=True)
        # basis of A
        idx = []
        for j2 in js:
            for a in range(j2 + 1):
                for b in range(j2 + 1):
                    idx.append((j2, a, b))
        self.idx = idx
        D = len(idx)
        pos = {t: i for i, t in enumerate(idx)}
        G = apply_site_maps(np.outer(v.conj(), v), Lam, n)
        G = 0.5 * (G + G.conj().T)
        self.Gmin = np.linalg.eigvalsh(G).min()
        Ginv = np.linalg.inv(G)
        # P_u = U^T A_u  for u = |j a beta0>, Q_w = Ginv B_w^T U
        Ufull = np.concatenate([SB[j2].reshape(N, -1) for j2 in js], 1)  # columns ordered (j2, a, beta)
        offs = {}; o = 0
        for j2 in js:
            offs[j2] = o; o += SB[j2].shape[1] * SB[j2].shape[2]
        P = {}; Q = {}
        for j2 in js:
            for a in range(j2 + 1):
                u = SB[j2][:, a, 0]
                Au = apply_site_maps(np.outer(u, v), Lam, n)
                P[(j2, a)] = Ufull.T @ Au
                Bw = apply_site_maps(np.outer(u, v.conj()), Xi, n)
                Q[(j2, a)] = Ginv @ Bw.T @ Ufull
        if verbose: print("  precompute %.1fs" % (time.time() - t0), flush=True)
        MG = np.zeros((D, D), dt)
        for j2 in js:
            dSj = SB[j2].shape[2]
            for a in range(j2 + 1):
                for b in range(j2 + 1):
                    row = pos[(j2, a, b)]
                    Pu = P[(j2, a)]; Qw = Q[(j2, b)]
                    for j2p in js:
                        nb = j2p + 1; dSp = SB[j2p].shape[2]; o = offs[j2p]
                        Pb = Pu[o:o + nb * dSp].reshape(nb, dSp, N)        # rows (b', beta)
                        Qa = Qw[:, o:o + nb * dSp].reshape(N, nb, dSp)     # cols (a', beta)
                        Tm = np.einsum('xsk,kys->yx', Pb, Qa, optimize=True)  # Tm[a', b'] = sum_beta <j' b' beta|C|j' a' beta>
                        for ap in range(nb):
                            for bp in range(nb):
                                MG[row, pos[(j2p, ap, bp)]] = np.sqrt(dSj / dSp) * Tm[ap, bp]
        self.MG = 0.5 * (MG + MG.conj().T)
        self.asym = np.abs(MG - MG.conj().T).max()
        # R restricted (v-independent; cached per (n, s))
        key = (n, s)
        if key not in _RCACHE:
            _RCACHE[key] = restricted_R(SB, js, idx, pos, n, s, Rs)
        self.R = _RCACHE[key]
        # forced eigenvalue-1 vectors: v g^T with g symmetric -> j=n, sum_a v_a e_{n,a,b}
        vs = SB[n][:, :, 0].T @ v
        F = np.zeros((D, n + 1), dt)
        for b in range(n + 1):
            for a in range(n + 1):
                F[pos[(n, a, b)], b] = vs[a]
        self.F = F
        self.time = time.time() - t0

    def spectrum(self):
        from scipy.linalg import eigh
        ev = eigh(self.MG, self.R, eigvals_only=True)
        # deflate forced: restrict to R-orthogonal complement of F
        RF = self.R @ self.F
        Qc, _ = np.linalg.qr(RF, mode='complete')
        C = Qc[:, self.F.shape[1]:]
        evd = eigh(C.conj().T @ self.MG @ C, C.conj().T @ self.R @ C, eigvals_only=True)
        return ev, evd

if __name__ == '__main__':
    import sys
    sys.path.insert(0, '.')
    from core import dicke
    for n in (3, 4, 5, 6):
        for k in range(1, n // 2 + 1):
            S = SymReduced(dicke(n, k, d=2), 0.4, n)
            ev, evd = S.spectrum()
            print(f"n={n} D({n},{k}) dimA={len(S.idx)} asym={S.asym:.1e}: min {ev.min():.5f} max {ev.max():.6f}  top(defl) {evd.max():.5f}  [{S.time:.1f}s]", flush=True)
