"""Per-factor representation data for U(n)-equivariant operators on mixed tensors (C^n)^{(x)r}.

Pattern F (subset of slots) = slots carrying the conjugate representation (U-bar).  The commutant
B^F = span{ V_p^{Gamma_F} : p in S_r } is block-diagonalised via highest-weight (HW) spaces:
for each dominant weight mu, H_mu (orthonormal, real) = vectors of weight mu killed by all raising operators;
an equivariant X acts as X_mu (x) I_{D_mu}, X_mu = H_mu^T X H_mu.

HS-orthonormal coordinates: basis operators B_k = E^mu_{ij}/sqrt(D_mu); y_k = <B_k, X>_HS = sqrt(D_mu) X_mu[i,j].
All data are real.
"""
import itertools
import numpy as np
from functools import lru_cache

def perm_op(n, perm):
    """V_p on (C^n)^{(x)r}: V_p (v_1 x ... x v_r) = v_{p^{-1}(1)} x ... ; i.e. slot j -> slot p[j]."""
    r = len(perm)
    N = n ** r
    idx = np.arange(N).reshape((n,) * r)
    # output tensor T'[i_{p(0)},...] = T[i_0,...]  => T' = transpose of T with axes moved
    # out axis p[j] gets input axis j: out = np.moveaxis(T, list(range(r)), perm)
    out = np.moveaxis(idx, list(range(r)), list(perm)).reshape(-1)
    M = np.zeros((N, N))
    M[out, np.arange(N)] = 1.0  # maps basis |in> to |out>
    # check: column for input multi-index (i_0..), row = position of that value after moveaxis
    # moveaxis gives out_tensor[...] = idx[...] rearranged; out[k] = input index stored at output pos k
    M = np.zeros((N, N))
    M[np.arange(N), out] = 1.0
    return M

def partial_transpose(M, n, r, F):
    if not F:
        return M.copy()
    T = M.reshape((n,) * (2 * r))
    axes = list(range(2 * r))
    for s in F:
        axes[s], axes[r + s] = axes[r + s], axes[s]
    return T.transpose(axes).reshape(n ** r, n ** r)

def weyl_dim(mu):
    n = len(mu)
    num = 1; den = 1
    for i in range(n):
        for j in range(i + 1, n):
            num *= (mu[i] - mu[j] + j - i); den *= (j - i)
    return num // den

class Factor:
    def __init__(self, n, r, F=()):
        self.n, self.r, self.F = n, r, tuple(sorted(F))
        N = n ** r
        self.N = N
        digits = np.array(list(itertools.product(range(n), repeat=r)))  # basis order = C order
        sign = np.array([-1 if s in self.F else 1 for s in range(r)])
        wt = np.zeros((N, n), dtype=int)
        for s in range(r):
            wt[np.arange(N), digits[:, s]] += sign[s]
        self.wt = wt
        # raising operators E_{a,a+1}
        raise_ops = []
        for a in range(n - 1):
            R = np.zeros((N, N))
            for s in range(r):
                # ket slot: e_a e_{a+1}^T maps digit a+1 -> a ; conj slot: -e_{a+1} e_a^T maps digit a -> a+1
                if s in self.F:
                    src, dst, c = a, a + 1, -1.0
                else:
                    src, dst, c = a + 1, a, 1.0
                rows = np.where(digits[:, s] == src)[0]
                nd = digits[rows].copy(); nd[:, s] = dst
                tgt = np.ravel_multi_index(nd.T, (n,) * r)
                R[tgt, rows] += c
            raise_ops.append(R)
        self.blocks = []  # list of (mu, D_mu, H_mu)
        for mu in sorted(set(map(tuple, wt)), reverse=True):
            if any(mu[i] < mu[i + 1] for i in range(n - 1)):
                continue
            sel = np.where((wt == np.array(mu)).all(1))[0]
            if len(sel) == 0:
                continue
            A = np.vstack([R[:, sel] for R in raise_ops]) if raise_ops else np.zeros((1, len(sel)))
            u, s_, vt = np.linalg.svd(A)
            rank = int((s_ > 1e-9).sum())
            null = vt[rank:].T  # in weight-space coords
            if null.shape[1] == 0:
                continue
            H = np.zeros((N, null.shape[1])); H[sel] = null
            self.blocks.append((mu, weyl_dim(mu), H))
        self.m = [H.shape[1] for (_, _, H) in self.blocks]
        self.dimB = sum(mm * mm for mm in self.m)
        self.offsets = np.cumsum([0] + [mm * mm for mm in self.m])
        # sanity: sum D_mu m_mu = N
        assert sum(D * mm for (_, D, _), mm in zip(self.blocks, self.m)) == N, (n, r, F)
        # word operators
        self.perms = list(itertools.permutations(range(r)))
        self.W = [partial_transpose(perm_op(n, p), n, r, self.F) for p in self.perms]
        A = np.stack([self.coords_raw(Wp) for Wp in self.W], 1)  # dimB x r!
        assert np.linalg.matrix_rank(A, 1e-8) == self.dimB
        # basis operators B_k (HS-orthonormal)
        pinv = np.linalg.pinv(A)
        self.Bops = []
        for b, (mu, D, H) in enumerate(self.blocks):
            mm = self.m[b]
            for i in range(mm):
                for j in range(mm):
                    e = np.zeros(self.dimB)
                    e[self.offsets[b] + i * mm + j] = 1.0
                    c = pinv @ e
                    E = sum(ci * Wp for ci, Wp in zip(c, self.W))
                    self.Bops.append(E / np.sqrt(D))
        self.Bstack = np.stack(self.Bops)  # dimB x N x N

    def coords_raw(self, X):
        """Unscaled block entries X_mu[i,j] flattened."""
        return np.concatenate([(H.T @ X @ H).reshape(-1) for (_, _, H) in self.blocks])

    def coords(self, X):
        """HS-orthonormal coordinates y_k = <B_k, X>."""
        return np.einsum('kij,ij->k', self.Bstack, X)

    def op(self, y):
        return np.einsum('k,kij->ij', y, self.Bstack)

    def blockslices(self):
        return [(self.offsets[b], self.m[b]) for b in range(len(self.blocks))]

_cache = {}
def factor(n, r, F=()):
    key = (n, r, tuple(sorted(F)))
    if key not in _cache:
        _cache[key] = Factor(n, r, F)
    return _cache[key]

def map_matrix(fin, fout, fn):
    """Matrix of a linear map fn: End((C^n)^{(x)r_in}) -> End(...out) restricted to commutants, in HS coords."""
    cols = [fout.coords(fn(B)) for B in fin.Bops]
    return np.stack(cols, 1)

# ---------- elementary operator maps on (C^n)^{(x)r} -------------
def conj_perm(n, r, p, q):
    """X -> V_p X V_q^T."""
    Vp = perm_op(n, p); Vq = perm_op(n, q)
    return lambda X: Vp @ X @ Vq.T

def ptrace(n, r, s):
    """Trace out slot s: End(r) -> End(r-1), remaining slots in original order."""
    def fn(X):
        T = X.reshape((n,) * (2 * r))
        return np.trace(T, axis1=s, axis2=r + s).reshape(n ** (r - 1), n ** (r - 1))
    return fn

def insert_identity(n, r, s):
    """End(r-1) -> End(r): tensor identity at slot s (other slots keep order)."""
    def fn(X):
        Y = np.kron(X, np.eye(n)).reshape((n,) * (2 * r))  # identity at last slot
        # move last slot (r-1) to s for both ket and bra
        axes_k = list(range(r - 1)); axes_k.insert(s, r - 1)
        axes = axes_k + [r + a for a in axes_k]
        return Y.transpose(axes).reshape(n ** r, n ** r)
    return fn

if __name__ == "__main__":
    for n in (2, 3):
        for r in (2, 3, 4):
            for F in [(), (r - 1,), tuple(range(r - 2, r))]:
                if len(F) > r: continue
                f = factor(n, r, F)
                print(n, r, F, 'blocks', [(mu, D, mm) for (mu, D, _), mm in zip(f.blocks, f.m)], 'dimB', f.dimB)
                # orthonormality check
                G = np.einsum('kij,lij->kl', f.Bstack, f.Bstack)
                assert np.allclose(G, np.eye(f.dimB), atol=1e-9)
                # equivariance check: block decomposition reproduces product
                X = f.op(np.random.randn(f.dimB)); Y = f.op(np.random.randn(f.dimB))
                Z = X @ Y
                # check Z in commutant: coords reconstruct
                assert np.allclose(f.op(f.coords(Z)), Z, atol=1e-8)
    print("ok")
