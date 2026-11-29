# Core: r(C), compression operators, best-compression optimiser, adapted starts.
import numpy as np, itertools
from functools import reduce
from scipy.optimize import minimize
from scipy.linalg import expm

def proj_perp(n):
    """Rank-(d-1) projector I - n n^dag / |n|^2 (rank 2 on C^3)."""
    n = n / (np.linalg.norm(n) + 1e-300)
    return np.eye(len(n)) - np.outer(n, n.conj())

class Ctx:
    def __init__(self, d, k, t=0.5):
        self.d, self.k, self.t, self.N = d, k, t, d**k
        L = 'abcdefgh'; R = 'ABCDEFGH'
        self.subs = [J for r in range(k+1) for J in itertools.combinations(range(k), r)]
        self.E = {}
        for J in self.subs:
            rows = list(L[:k]); cols = list(R[:k])
            for s in J: cols[s] = rows[s]
            inp = ''.join(rows) + ''.join(cols)
            keep = [s for s in range(k) if s not in J]
            out = ''.join(rows[s] for s in keep) + ''.join(cols[s] for s in keep)
            self.E[J] = inp + '->' + out
        # Hermitian basis of d x d matrices (d^2 elements)
        B = []
        for a in range(d):
            M = np.zeros((d, d), complex); M[a, a] = 1; B.append(M)
        for a in range(d):
            for b in range(a+1, d):
                M = np.zeros((d, d), complex); M[a, b] = 1; M[b, a] = 1; B.append(M)
                M = np.zeros((d, d), complex); M[a, b] = -1j; M[b, a] = 1j; B.append(M)
        self.herm = B

    def q(self, C):
        d, k, t = self.d, self.k, self.t
        T = C.reshape((d,)*(2*k)); q = 0.0
        for J in self.subs:
            X = np.einsum(self.E[J], T)
            q += (-t)**len(J) * np.vdot(X, X).real
        return q

    def r(self, C):
        return self.q(C) / np.vdot(C, C).real

    def build(self, C, sites, x, pqeq=False, unit=False):
        d, k = self.d, self.k
        Lm = [np.eye(d)]*k; Rm = [np.eye(d)]*k; off = 0
        for s in sites:
            nP = x[off:off+3] + 1j*x[off+3:off+6]; off += 6
            if pqeq: nQ = nP
            else:
                nQ = x[off:off+3] + 1j*x[off+3:off+6]; off += 6
            Lm[s] = proj_perp(nP); Rm[s] = proj_perp(nQ)
        Cw = C
        if unit:
            Wm = [np.eye(d)]*k
            for j in range(k):
                if j in sites: continue
                th = x[off:off+9]; off += 9
                H = sum(th[a]*self.herm[a] for a in range(d*d))
                Wm[j] = expm(1j*H)
            W = reduce(np.kron, Wm)
            Cw = W @ C @ W.conj().T
        return reduce(np.kron, Lm) @ Cw @ reduce(np.kron, Rm)

    def obj(self, x, C, sites, pqeq, unit):
        Cc = self.build(C, sites, x, pqeq, unit)
        n2 = np.vdot(Cc, Cc).real
        if n2 < 1e-12*np.vdot(C, C).real:
            return 10.0
        return self.r(Cc)

    def red(self, Pi, i):
        d, k = self.d, self.k
        A = d**i; B = d**(k-1-i)
        M = Pi.reshape(A, d, B, A, d, B)
        return np.einsum('xiyxjy->ij', M)

    def adapted(self, C, i):
        """Top-2 / bottom-2 eigenprojectors of the copy-i reduced range / co-range projectors.
        Returns list of (nP, nQ): P = I - nP nP^dag etc."""
        U, s, Vh = np.linalg.svd(C)
        Ur = U[:, :2]; Vr = Vh[:2].conj().T
        wL, vL = np.linalg.eigh(self.red(Ur @ Ur.conj().T, i))
        wR, vR = np.linalg.eigh(self.red(Vr @ Vr.conj().T, i))
        # top-2 projector = I - v_min v_min^dag ; bottom-2 projector = I - v_max v_max^dag
        return [(vL[:, 0], vR[:, 0]), (vL[:, -1], vR[:, -1])]

    def local_support_ranks(self, C, tol=1e-9):
        U, s, Vh = np.linalg.svd(C)
        Ur = U[:, :2]; Vr = Vh[:2].conj().T
        out = []
        for i in range(self.k):
            w1 = np.linalg.eigvalsh(self.red(Ur @ Ur.conj().T, i))
            w2 = np.linalg.eigvalsh(self.red(Vr @ Vr.conj().T, i))
            out.append((int((w1 > tol).sum()), int((w2 > tol).sum())))
        return out

    def best_comp(self, C, mode='single', pqeq=False, unit=False, nstart=4, rng=None, adapted=True):
        """min over compressions (sites, rank-2 P,Q) of r((P..)C(Q..)). mode: 'single' or 'pair'."""
        rng = rng if rng is not None else np.random.default_rng(0)
        k = self.k
        site_sets = [(i,) for i in range(k)] if mode == 'single' else list(itertools.combinations(range(k), 2))
        per = 6 if pqeq else 12
        best = (np.inf, None, None)
        for sites in site_sets:
            dim = per*len(sites) + (9*(k-len(sites)) if unit else 0)
            starts = []
            if adapted:
                if len(sites) == 1:
                    for (nP, nQ) in self.adapted(C, sites[0]):
                        starts.append([(nP, nQ)])
                else:
                    A = self.adapted(C, sites[0]); B = self.adapted(C, sites[1])
                    for a in A:
                        for b in B:
                            starts.append([a, b])
            xs = []
            for pairs in starts:
                v = []
                for (nP, nQ) in pairs:
                    v += [nP.real, nP.imag] + ([] if pqeq else [nQ.real, nQ.imag])
                v = np.concatenate(v); v = np.concatenate([v, np.zeros(dim - len(v))])
                xs.append(v)
            for _ in range(nstart):
                xs.append(rng.standard_normal(dim))
            for x0 in xs:
                res = minimize(self.obj, x0, args=(C, sites, pqeq, unit), method='BFGS',
                               options={'gtol': 1e-9, 'maxiter': 300})
                if res.fun < best[0]:
                    best = (float(res.fun), sites, res.x)
        return best[0], best[1]

def rand_rank2(N, rng):
    F = rng.standard_normal((N, 2)) + 1j*rng.standard_normal((N, 2))
    A = rng.standard_normal((N, 2)) + 1j*rng.standard_normal((N, 2))
    return F @ A.conj().T
