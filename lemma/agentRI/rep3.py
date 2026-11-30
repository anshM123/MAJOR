"""Three-replica relaxation for strongly balanced rank-two projectors, copy-symmetrised.

T(tau) = Tr[Pi^{(x)3} (x)_nu tau_nu], tau_nu in S_3 (U(3)^N-twirl data), symmetrised over site permutations:
T depends on counts n of the six permutations.  Z = twirl(Pi^{(x)3}) lies in C[S_3]^{(x)N}; its blocks over the
irreps lambda = (3), (21), (111) are  M = prod_nu d_lam/(6 dim V_lam) sum_tau T(tau) (x) rho_lam(tau_nu^{-1}).

Constraints (all valid for every strongly balanced rank-two projector Pi):
  Z >= 0;  Pi^{(x)2} (x) I - Pi^{(x)3} >= 0 (twirled);  global moments;  Lambda^3 ran Pi = 0
  (sum_sigma sgn(sigma) T(sigma^{(x)N} tau) = 0 for all tau);  strong balance (one-site three-replica marginals are
  fixed);  two-replica marginal = enumerator A_j, with the LP constraints (MacWilliams, B >= A, shadow, A_1 = B_1 = 0).
"""
import itertools
from math import comb, factorial
import numpy as np
from polys import Mono, multinom

PERMS = [(0, 1, 2), (1, 0, 2), (2, 1, 0), (0, 2, 1), (1, 2, 0), (2, 0, 1)]  # e,(01),(02),(12),c,c^2
PIDX = {p: i for i, p in enumerate(PERMS)}
SGN = [1, -1, -1, -1, 1, 1]


def pmul(p, q):  # (p q)(i) = p(q(i))
    return tuple(p[q[i]] for i in range(3))


def pinv(p):
    r = [0] * 3
    for i in range(3):
        r[p[i]] = i
    return tuple(r)


def perm_op(p):
    """operator on (C^3)^{(x)3}: replica i is sent to replica p(i)."""
    Pm = np.zeros((27, 27))
    for idx in itertools.product(range(3), repeat=3):
        out = [0] * 3
        for i in range(3):
            out[p[i]] = idx[i]
        Pm[np.ravel_multi_index(out, (3,) * 3), np.ravel_multi_index(idx, (3,) * 3)] = 1
    return Pm


def rho_std(p):
    U = np.array([[1, -1, 0], [1, 1, -2]]).T / np.array([np.sqrt(2), np.sqrt(6)])
    Pm = np.zeros((3, 3))
    for i in range(3):
        Pm[p[i], i] = 1
    return U.T @ Pm @ U


class Rep3:
    def __init__(self, N):
        self.N = N
        self.P = Mono(N, nv=6)
        self.mons = self.P.mons[N]
        self.M = len(self.mons)
        self.idx = self.P.index[N]

    def vec(self, counts):
        return self.idx[tuple(counts)]

    def counts_of(self, taus):
        c = [0] * 6
        for t in taus:
            c[PIDX[t]] += 1
        return c

    def blocks(self):
        P = self.P; N = self.N
        # per-site linear forms
        triv = P.linear([1.0] * 6)
        sgn = P.linear([float(s) for s in SGN])
        R = [rho_std(pinv(p)) for p in PERMS]
        Xe = {(r, c): P.linear([R[k][r, c] for k in range(6)]) for r in range(2) for c in range(2)}

        def pows(L, kmax):
            out = [P.one()]
            for k in range(1, kmax + 1):
                out.append(P.mul(out[-1], k - 1, L, 1))
            return out
        Xp = {key: pows(L, N) for key, L in Xe.items()}
        tp = pows(triv, N); sp = pows(sgn, N)
        det = P.mul(Xe[(0, 0)], 1, Xe[(1, 1)], 1) - P.mul(Xe[(0, 1)], 1, Xe[(1, 0)], 1)
        detp = [P.one()]
        for k in range(1, N // 2 + 1):
            detp.append(P.mul(detp[-1], 2 * (k - 1), det, 2))
        out = []
        cst = {0: 1 / 60, 1: 2 / 48, 2: 1 / 6}
        for k2 in range(N + 1):
            Rs = []
            for i in range(k2 // 2 + 1):
                m = k2 - 2 * i
                Rm = np.zeros((m + 1, m + 1, P.size(k2)), complex)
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
                        Rm[rp, r] = P.mul(acc, m, detp[i], 2 * i)
                mult_i = comb(k2, i) - (comb(k2, i - 1) if i > 0 else 0)
                Rs.append((m, mult_i, Rm))
            rest = N - k2
            for k3 in range(rest + 1):
                k1 = rest - k3
                Sp = P.mul(tp[k3], k3, sp[k1], k1)
                c = cst[0] ** k3 * cst[1] ** k2 * cst[2] ** k1
                assign = factorial(N) // (factorial(k3) * factorial(k2) * factorial(k1))
                for (m, mult_i, Rm) in Rs:
                    C = np.zeros((m + 1, m + 1, self.M))
                    for rp in range(m + 1):
                        for r in range(m + 1):
                            C[rp, r] = (c * P.mul(Rm[rp, r], k2, Sp, rest)).real
                    mult = assign * mult_i * 10 ** k3 * 8 ** k2
                    out.append((mult, C, (k3, k2, k1, m)))
        return out

    # linear maps
    def left_mult(self, s):
        """index map n -> counts of sigma*tau (sigma global)."""
        out = np.zeros(self.M, int)
        for i, n in enumerate(self.mons):
            c = [0] * 6
            for k in range(6):
                c[PIDX[pmul(PERMS[s], PERMS[k])]] += n[k]
            out[i] = self.idx[tuple(c)]
        return out

    def conj_map(self, s):
        out = np.zeros(self.M, int)
        g = PERMS[s]; gi = pinv(g)
        for i, n in enumerate(self.mons):
            c = [0] * 6
            for k in range(6):
                c[PIDX[pmul(pmul(g, PERMS[k]), gi)]] += n[k]
            out[i] = self.idx[tuple(c)]
        return out

    def inv_map(self):
        out = np.zeros(self.M, int)
        for i, n in enumerate(self.mons):
            c = [0] * 6
            for k in range(6):
                c[PIDX[pinv(PERMS[k])]] += n[k]
            out[i] = self.idx[tuple(c)]
        return out

    def trace3_matrix(self):
        """T'(n) = Tr[(Pi^2 (x) I) tau] = 3^{#fix 2} T(reduced)/2 as a matrix on T (replica index 2 = third)."""
        Mt = np.zeros((self.M, self.M))
        red = {}
        for k, p in enumerate(PERMS):
            # trace out replica 2: follow the cycle through 2
            if p[2] == 2:
                red[k] = (PIDX[p], 3.0)
            else:
                q = list(p)
                j = pinv(p)[2]  # j -> 2 -> p[2]
                q[j] = p[2]; q[2] = 2
                red[k] = (PIDX[tuple(q)], 1.0)
        for i, n in enumerate(self.mons):
            c = [0] * 6; f = 1.0
            for k in range(6):
                rk, w = red[k]
                c[rk] += n[k]; f *= w ** n[k]
            Mt[i, self.idx[tuple(c)]] += f / 2
        return Mt

    def two_replica_index(self, k):
        c = [0] * 6; c[0] = self.N - k; c[1] = k
        return self.idx[tuple(c)]


def T_explicit(Pi, N, taus):
    """Tr[Pi^{(x)3} (x)_nu tau_nu] for explicit Pi (dense, Hermitian rank <= few), via its eigenvectors."""
    ev, V = np.linalg.eigh(Pi)
    vecs = [(ev[k], V[:, k].reshape((3,) * N)) for k in range(len(ev)) if abs(ev[k]) > 1e-12]
    letters = iter('abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ')
    inl = [[next(letters) for nu in range(N)] for i in range(3)]
    outl = [[None] * N for i in range(3)]
    for nu, p in enumerate(taus):
        for i in range(3):
            outl[p[i]][nu] = inl[i][nu]
    # Tr[X tau] = sum_idx <idx|X|tau idx>, X = |abc><abc| : = sum conj(a)(idx_0) ... (abc)(tau idx)
    rows = [''.join(inl[i]) for i in range(3)]
    cols = [''.join(outl[i]) for i in range(3)]
    spec = ','.join(rows + cols) + '->'
    tot = 0
    for la, a in vecs:
        for lb, b in vecs:
            for lc, c in vecs:
                tot += la * lb * lc * np.einsum(spec, a, b, c, a.conj(), b.conj(), c.conj())
    return tot
