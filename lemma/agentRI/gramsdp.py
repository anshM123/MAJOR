"""Clifford-symmetrised Gram SDP for rank-two qutrit codes ((N,2,2))_3 (strongly balanced rank-two projectors).

Variables: y(n) = orbit averages of H_{a,b} = conj(f_a) f_b, f_a = Tr(Pi D_a), over the orbits of
SL(2,3)^N x| S_N on pairs (a,b) of Weyl labels; n = counts of the 7 per-site pair types (sitealg.py).
Derived: G_{a,b} = Tr(Pi D_a^* Pi D_b) = 3^{-N} sum_c alpha beta H_{a-c,b-c}  (linear in y).
Valid constraints (rank-two projector Pi):
  H >= 0,  G >= 0,  G - H/2 >= 0,  3^N I - G >= 0 (G/3^N is a rank-4 projector), 3^N I - (G - H/2) >= 0 (rank 3),
  H_{00} = 4, projector rows  f_a = Tr(Pi^2 D_a)  (H_{0a} = 2 f_a),
  strong balance: G_{aa} = 0 for wt a = 1 (Pi E Pi = 0),
  shadow inequalities on A_j = 1/4 sum_{wt a = j} H_{aa}.
Objective: q_N = 2 (5/6)^N sum_j (-1/5)^j B_j,  B_j = 1/2 sum_{wt a = j} G_{aa}.
"""
import itertools
from math import comb, factorial
import numpy as np
import sitealg as S
from polys import Mono, multinom

TS = S.TSIZE


class Model:
    def __init__(self, N, verbose=True):
        self.N = N
        self.P = Mono(N)
        self.mons = self.P.mons[N]
        self.M = len(self.mons)
        self.osize = np.array([multinom(n) * np.prod([float(TS[t]) ** n[t] for t in range(7)]) for n in self.mons])
        self.idx = self.P.index[N]
        self.KG = S.kernel_G()
        self.KP = S.kernel_P()
        self.verbose = verbose
        self._symK = None

    # ---------- linear maps in y-coordinates ----------
    def symK(self, K):
        """matrix Sym(K)[m, n] = coef_{z^n} prod_t (K_t . z)^{m_t}."""
        P = self.P; N = self.N
        L = [P.linear(K[t]) for t in range(7)]
        pw = [[P.one()] for t in range(7)]
        for t in range(7):
            for k in range(1, N + 1):
                pw[t].append(P.mul(pw[t][-1], k - 1, L[t], 1))
        out = np.zeros((self.M, self.M), complex)
        cache = {(): (P.one(), 0)}

        def pref(m, k):
            key = tuple(m[:k])
            if key in cache:
                return cache[key]
            prev, d = pref(m, k - 1)
            e = m[k - 1]
            r = (P.mul(prev, d, pw[k - 1][e], e), d + e)
            cache[key] = r
            return r

        for i, m in enumerate(self.mons):
            v, d = pref(list(m), 7)
            out[i] = v
        return out

    def Gmap(self):
        if self._symK is None:
            self._symK = self.symK(self.KG) / 3.0 ** self.N
        return self._symK

    def proj_rows(self):
        """rows R_k with  y(0-row, weight k) = (2/3^N) sum_n R_k[n] y(n)."""
        P = self.P; N = self.N
        L0 = P.linear(self.KP[0]); L1 = P.linear(self.KP[1])
        rows = []; lhs = []
        for k in range(N + 1):
            v = P.mul(P.power(L0, N - k), N - k, P.power(L1, k), k)
            rows.append(v)
            n = [0] * 7; n[0] = N - k; n[1] = k
            lhs.append(self.idx[tuple(n)])
        return np.array(rows), lhs

    def diag_index(self, j):
        n = [0] * 7; n[0] = self.N - j; n[3] = j
        return self.idx[tuple(n)]

    def identity_vec(self):
        v = np.zeros(self.M)
        for j in range(self.N + 1):
            v[self.diag_index(j)] = 1.0
        return v

    # ---------- block diagonalisation ----------
    def blocks(self):
        """list of (mult, C) with C of shape (s, s, M): block(Y) = sum_n y(n) C[:, :, n] (Hermitian for Hermitian Y)."""
        P = self.P; N = self.N
        XT, scal = S.block_structure()
        Xe = {}
        for (r, c) in itertools.product(range(2), range(2)):
            Xe[(r, c)] = P.linear([XT[t][r, c] for t in range(7)])
        sl = [P.linear(sc) for (_, sc) in scal]
        dims = [dd for (dd, _) in scal]
        # powers
        def pows(L):
            out = [P.one()]
            for k in range(1, N + 1):
                out.append(P.mul(out[-1], k - 1, L, 1))
            return out
        Xp = {key: pows(L) for key, L in Xe.items()}
        sp = [pows(L) for L in sl]
        det = P.mul(Xe[(0, 0)], 1, Xe[(1, 1)], 1) - P.mul(Xe[(0, 1)], 1, Xe[(1, 0)], 1)
        detp = [P.one()]
        for k in range(1, N // 2 + 1):
            detp.append(P.mul(detp[-1], 2 * (k - 1), det, 2))
        out = []
        for kT in range(N + 1):
            Rs = []
            for i in range(kT // 2 + 1):
                m = kT - 2 * i
                R = np.zeros((m + 1, m + 1, P.size(kT)), complex)
                for rp in range(m + 1):
                    for r in range(m + 1):
                        acc = np.zeros(P.size(m), complex)
                        for u in range(0, min(m - r, rp) + 1):
                            v = rp - u
                            if v > r:
                                continue
                            t1 = P.mul(Xp[(0, 0)][m - r - u], m - r - u, Xp[(1, 0)][u], u)
                            t2 = P.mul(Xp[(0, 1)][r - v], r - v, Xp[(1, 1)][v], v)
                            acc += comb(m - r, u) * comb(r, v) * P.mul(t1, m - r, t2, r)
                        acc = acc * np.sqrt(comb(m, r) / comb(m, rp))
                        R[rp, r] = P.mul(acc, m, detp[i], 2 * i)
                mult_i = comb(kT, i) - (comb(kT, i - 1) if i > 0 else 0)
                Rs.append((m, mult_i, R))
            rest = N - kT
            for ka in range(rest + 1):
                for kb in range(rest - ka + 1):
                    kc = rest - ka - kb
                    Sp = P.mul(P.mul(sp[0][ka], ka, sp[1][kb], kb), ka + kb, sp[2][kc], kc)
                    assign = factorial(N) // (factorial(kT) * factorial(ka) * factorial(kb) * factorial(kc))
                    extra = dims[0] ** ka * dims[1] ** kb * dims[2] ** kc
                    for (m, mult_i, R) in Rs:
                        C = np.zeros((m + 1, m + 1, self.M), complex)
                        for rp in range(m + 1):
                            for r in range(m + 1):
                                C[rp, r] = P.mul(R[rp, r], kT, Sp, rest)
                        out.append((assign * mult_i * extra, C, (kT, ka, kb, kc, m)))
        return out

    # ---------- objective / enumerators ----------
    def Bj_coeffs(self, Gm):
        """B_j as linear functionals of y."""
        rows = []
        for j in range(self.N + 1):
            k = self.diag_index(j)
            rows.append(0.5 * self.osize[k] * Gm[k])
        return np.array(rows)

    def Aj_coeffs(self):
        rows = []
        for j in range(self.N + 1):
            v = np.zeros(self.M); k = self.diag_index(j)
            v[k] = 0.25 * self.osize[k]
            rows.append(v)
        return np.array(rows)

    def shadow_matrix(self):
        """S_m = sum_j A_j c[m, j] (coefficients of A(4x+2y, x-y)) >= 0."""
        N = self.N
        c = np.zeros((N + 1, N + 1))
        for j in range(N + 1):
            for h in range(N - j + 1):
                for g in range(j + 1):
                    c[h + g, j] += comb(N - j, h) * 4 ** (N - j - h) * 2 ** h * comb(j, g) * (-1) ** g
        return c

    def q_coeffs(self, Bc):
        N = self.N
        return 2 * (5 / 6) ** N * sum((-0.2) ** j * Bc[j] for j in range(N + 1))


# ---------- explicit data from a projector (validation) ----------
def labels(N):
    return list(itertools.product(S.LAB, repeat=N))


def f_vector(Pi, N):
    labs = labels(N)
    f = np.zeros(len(labs), complex)
    for i, lab in enumerate(labs):
        Dm = np.array([[1.0 + 0j]])
        for a in lab:
            Dm = np.kron(Dm, S.DM[S.idx(a)])
        f[i] = np.trace(Pi @ Dm)
    return f


def orbit_average(Mat, N, model):
    labs = labels(N)
    ti = np.array([[S.idx(a) for a in lab] for lab in labs])  # L x N
    L = len(labs)
    ysum = np.zeros(model.M, complex); cnt = np.zeros(model.M)
    B = N + 1
    for i in range(L):
        types = S.TYPE[ti[i][None, :], ti]  # L x N : type of (a_i, b) per site
        counts = np.zeros((L, 7), int)
        for t in range(7):
            counts[:, t] = (types == t).sum(1)
        for j in range(L):
            k = model.idx[tuple(counts[j])]
            ysum[k] += Mat[i, j]; cnt[k] += 1
    return ysum / cnt


if __name__ == '__main__':
    import sys
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 2
    md = Model(N)
    rng = np.random.default_rng(1)
    Q, _ = np.linalg.qr(rng.standard_normal((3 ** N, 2)) + 1j * rng.standard_normal((3 ** N, 2)))
    Pi = Q @ Q.conj().T
    f = f_vector(Pi, N)
    H = np.outer(f.conj(), f)
    labs = labels(N)
    Dms = []
    for lab in labs:
        Dm = np.array([[1.0 + 0j]])
        for a in lab:
            Dm = np.kron(Dm, S.DM[S.idx(a)])
        Dms.append(Dm)
    G = np.array([[np.trace(Pi @ Da.conj().T @ Pi @ Db) for Db in Dms] for Da in Dms])
    y = orbit_average(H, N, md)
    yG = orbit_average(G, N, md)
    print('y imag max', abs(y.imag).max())
    Gm = md.Gmap()
    print('G-map error', abs(Gm @ y - yG).max())
    R, lhs = md.proj_rows()
    print('proj rows error', abs(y[lhs] - 2 / 3 ** N * (R @ y)).max())
    # blocks vs spectrum of the averaged matrix
    Hbar = np.array([[y[0] for _ in range(1)]])
    blocks = md.blocks()
    tot = sum(mu * C.shape[0] for mu, C, _ in blocks)
    print('total dim from blocks', tot, '=', 9 ** N)
    evs = []
    for mu, C, info in blocks:
        Bm = np.tensordot(C, y.real, axes=([2], [0]))
        assert np.allclose(Bm, Bm.conj().T), info
        e = np.linalg.eigvalsh(Bm)
        evs += list(np.repeat(e, mu))
    evs = np.sort(evs)
    # explicit averaged matrix
    ti = np.array([[S.idx(a) for a in lab] for lab in labs])
    Hb = np.zeros((len(labs), len(labs)))
    for i in range(len(labs)):
        types = S.TYPE[ti[i][None, :], ti]
        for j in range(len(labs)):
            n = [0] * 7
            for t in types[j]:
                n[t] += 1
            Hb[i, j] = y[md.idx[tuple(n)]].real
    ev2 = np.sort(np.linalg.eigvalsh(Hb))
    print('block spectrum vs explicit', abs(evs - ev2).max(), ev2[-3:])
    from qtools_local import q_dense
    Bc = md.Bj_coeffs(Gm)
    qv = md.q_coeffs(Bc) @ y
    print('q from y', qv, 'direct', q_dense(Pi, N).real)
