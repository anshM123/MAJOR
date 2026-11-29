"""Agent R library: law of N (number of sites in Omega) for psi = vec C / ||C||, C on (C^d)^{(x)k}, and
maximisation of <psi| f(N) |psi> over Schmidt-rank-<=2 psi (rank C <= 2) by alternating eigenproblems.

Omega-adapted coordinates: per site the pair (r_i, c_i) is a 9-dim index; Q is a unitary whose column 0 is
Omega = vec(I)/sqrt(d).  In these coordinates every f(N) (indeed every function of the Omega-set T) is diagonal.
"""
import numpy as np
from scipy.sparse.linalg import eigsh, LinearOperator
from math import comb

class Law:
    def __init__(self, k, d=3):
        self.k, self.d = k, d
        self.D = d ** k
        om = np.eye(d).reshape(d * d) / np.sqrt(d)
        M = np.eye(d * d, dtype=complex); M[:, 0] = om
        Q, _ = np.linalg.qr(M)
        Q[:, 0] = om  # fix phase
        self.Q = Q
        idx = np.indices((d * d,) * k)
        self.cnt = (idx == 0).sum(axis=0)          # number of Omega sites per basis vector
        # subset label: bitmask of Omega sites
        self.mask = sum(((idx[i] == 0).astype(int) << i) for i in range(k))
        self.perm = [a for i in range(k) for a in (i, k + i)]
        self.iperm = list(np.argsort(self.perm))

    def to_Z(self, C):
        k, d = self.k, self.d
        T = C.reshape((d,) * (2 * k)).transpose(self.perm).reshape((d * d,) * k)
        for i in range(k):
            T = np.moveaxis(np.tensordot(self.Q.conj().T, T, axes=([1], [i])), 0, i)
        return T

    def from_Z(self, Z):
        k, d = self.k, self.d
        T = Z
        for i in range(k):
            T = np.moveaxis(np.tensordot(self.Q, T, axes=([1], [i])), 0, i)
        return T.reshape((d,) * (2 * k)).transpose(self.iperm).reshape(self.D, self.D)

    def law(self, C):
        Z = self.to_Z(C); a = np.abs(Z) ** 2
        p = np.bincount(self.cnt.ravel(), weights=a.ravel(), minlength=self.k + 1)
        return p / p.sum()

    def setlaw(self, C):
        """P(T = S) for all 2^k subsets S (bitmask)."""
        Z = self.to_Z(C); a = np.abs(Z) ** 2
        p = np.bincount(self.mask.ravel(), weights=a.ravel(), minlength=2 ** self.k)
        return p / p.sum()

    def apply(self, C, wdiag):
        return self.from_Z(wdiag * self.to_Z(C))

    def wdiag_from_f(self, f):
        return np.asarray(f, dtype=float)[self.cnt]

    def wdiag_from_setf(self, g):
        return np.asarray(g, dtype=float)[self.mask]

    # ---------- maximisation over rank <= 2 ----------
    def maximise(self, wdiag, starts=20, iters=200, tol=1e-12, seed=0, init=None, verbose=False):
        rng = np.random.default_rng(seed)
        D = self.D
        best, bestC = -np.inf, None
        inits = list(init or [])
        for s in range(starts + len(inits)):
            if s < len(inits):
                C0 = inits[s]
                U, sv, Vh = np.linalg.svd(C0); V = Vh[:2].conj().T
            else:
                V = np.linalg.qr(rng.standard_normal((D, 2)) + 1j * rng.standard_normal((D, 2)))[0]
            val_old = -np.inf
            side = 'V'
            X = None
            for it in range(iters):
                if side == 'V':   # C = X V^dag, optimise X
                    def mv(x, V=V):
                        Xm = x.reshape(D, 2); return (self.apply(Xm @ V.conj().T, wdiag) @ V).ravel()
                else:             # C = U Y^dag, optimise Y
                    def mv(x, U=V):
                        Ym = x.reshape(D, 2); return (self.apply(U @ Ym.conj().T, wdiag).conj().T @ U).ravel()
                op = LinearOperator((2 * D, 2 * D), matvec=mv, dtype=complex)
                v0 = X.ravel() if X is not None else None
                try:
                    lam, vec = eigsh(op, k=1, which='LA', tol=1e-13, v0=v0)
                except Exception:
                    Mden = np.column_stack([mv(e) for e in np.eye(2 * D, dtype=complex)])
                    w_, v_ = np.linalg.eigh((Mden + Mden.conj().T) / 2)
                    lam, vec = w_[-1:], v_[:, -1:]
                X = vec[:, 0].reshape(D, 2)
                val = lam[0]
                if side == 'V':
                    C = X @ V.conj().T
                    U_, _, _ = np.linalg.svd(X, full_matrices=False); V = U_[:, :2]; side = 'U'
                    # next: C = U Y^dag with U = V(new); Y = C^dag U
                    X = (C.conj().T @ V)
                else:
                    C = V @ X.conj().T
                    U_, _, _ = np.linalg.svd(X, full_matrices=False); V = U_[:, :2]; side = 'V'
                    X = C @ V
                if val - val_old < tol:
                    break
                val_old = val
            C = C / np.linalg.norm(C)
            if verbose:
                print(f"  start {s}: {val:.10f} ({it} its)", flush=True)
            if val > best:
                best, bestC = val, C
        return best, bestC

def extremal(k, d=3):
    """Pi_2 (x) |e><e|^{(x)(k-1)}"""
    P = np.diag([1., 1.] + [0.] * (d - 2)); e = np.zeros((d, d)); e[0, 0] = 1
    C = P
    for _ in range(k - 1):
        C = np.kron(C, e)
    return C.astype(complex)

def law_star(k, d=3):
    """law of Bern(2/d) + Bin(k-1, 1/d)"""
    p = np.zeros(k + 1)
    for b, pb in ((0, 1 - 2 / d), (1, 2 / d)):
        for j in range(k):
            p[b + j] += pb * comb(k - 1, j) * (1 / d) ** j * (1 - 1 / d) ** (k - 1 - j)
    return p

def tails(p):
    return np.array([p[m:].sum() for m in range(len(p))])

def factmom(p, j):
    return sum(comb(n, j) * p[n] for n in range(len(p)))
