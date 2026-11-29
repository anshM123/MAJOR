"""Per-copy-weighted q_k(t,C) = sum_J prod_{i in J}(-t_i) ||Tr_J C||_F^2 on (C^d)^{(x)k}.
C is an N x N matrix (N = d^k); vec is row-major.  Dense M = sum_J w_J G_J is used for k<=3,
matrix-free einsum matvec otherwise."""
import itertools
import numpy as np
from scipy.optimize import minimize


class Model:
    def __init__(self, d, k, dense=None):
        self.d, self.k = d, k
        self.N = d ** k
        self.subs = [J for r in range(k + 1) for J in itertools.combinations(range(k), r)]
        self.dense = (k <= 3) if dense is None else dense
        self.t = None
        if self.dense:
            N2 = self.N ** 2
            G = np.zeros((len(self.subs), N2, N2))
            for a, J in enumerate(self.subs):
                for m in range(N2):
                    E = np.zeros(N2); E[m] = 1.0
                    G[a, :, m] = self._embed(self._ptrace(E.reshape(self.N, self.N), J), J).ravel()
            self.G = G

    # --- partial trace and its adjoint -------------------------------------------------
    def _ptrace(self, X, J):
        d, k = self.d, self.k
        L, R = 'abcdefgh'[:k], 'ijklmnop'[:k]
        rows, cols = list(L), list(R)
        for s in J:
            cols[s] = rows[s]
        out = ''.join(rows[s] for s in range(k) if s not in J) + ''.join(cols[s] for s in range(k) if s not in J)
        T = X.reshape((d,) * (2 * k))
        res = np.einsum(''.join(rows) + ''.join(cols) + '->' + out, T)
        m = d ** (k - len(J))
        return res.reshape(m, m)

    def _embed(self, Y, J):
        """adjoint of _ptrace: Y (x) I_J, placed on the right copies."""
        d, k = self.d, self.k
        rem = [s for s in range(k) if s not in J]
        L, R = 'abcdefgh'[:k], 'ijklmnop'[:k]
        T = Y.reshape((d,) * (2 * len(rem)))
        inner = ''.join(L[s] for s in rem) + ''.join(R[s] for s in rem)
        ops = [inner] + [L[s] + R[s] for s in J]
        res = np.einsum(','.join(ops) + '->' + L + R, T, *([np.eye(d)] * len(J)))
        return res.reshape(self.N, self.N)

    def weights(self, t):
        return np.array([np.prod([-t[i] for i in J]) if J else 1.0 for J in self.subs])

    def set_t(self, t):
        self.t = np.asarray(t, float)
        self.w = self.weights(self.t)
        if self.dense:
            self.M = np.tensordot(self.w, self.G, axes=1)

    def apply(self, C):
        """returns M vec(C) as an N x N matrix, where q(C) = <C, apply(C)>."""
        if self.dense:
            return (self.M @ C.ravel()).reshape(self.N, self.N)
        out = np.zeros((self.N, self.N), complex)
        for a, J in enumerate(self.subs):
            out += self.w[a] * self._embed(self._ptrace(C, J), J)
        return out

    def q(self, C):
        return np.vdot(C, self.apply(C)).real / np.vdot(C, C).real

    def copyterms(self, C):
        """||Tr_J C||^2 for every J (dict)."""
        return {J: np.linalg.norm(self._ptrace(C, J)) ** 2 for J in self.subs}


def unpack(x, N, r):
    n = 2 * N * r
    z = x[:n] + 1j * x[n:]
    return z[:N * r].reshape(N, r), z[N * r:].reshape(N, r)


def fg(x, model, N, r):
    F, A = unpack(x, N, r)
    C = F @ A.conj().T
    c = model.apply(C)
    n2 = np.vdot(C, C).real
    f = np.vdot(C, c).real / n2
    H = (c - f * C) / n2
    gF = 2 * H @ A
    gA = 2 * H.conj().T @ F
    g = np.concatenate([gF.ravel(), gA.ravel()])
    return f, np.concatenate([g.real, g.imag])


def seeds_product(d, k, r=2):
    """rank-2 witnesses Pi_2 on copy i (x) |e><e| on the other copies, for each i."""
    N = d ** k
    out = []
    for i in range(k):
        # basis vectors: copy i in span(e0,e1), others e0
        cols = []
        for a in range(2):
            idx = [0] * k
            idx[i] = a
            v = np.zeros((d,) * k); v[tuple(idx)] = 1
            cols.append(v.ravel())
        F = np.array(cols).T  # N x 2
        # Pi_2 = sum_a |v_a><v_a| with v_a = e_a (x) e0...
        out.append(F)
    return out


def min_ratio(model, t, r=2, restarts=30, rng=None, maxiter=4000, use_seeds=True, return_C=False):
    """min over rank-<=r C of q(t,C)/||C||^2 (local minimisation from random + witness starts)."""
    if rng is None:
        rng = np.random.default_rng(0)
    model.set_t(t)
    N = model.N
    best, bestC = np.inf, None
    xs = []
    for F in seeds_product(model.d, model.k):
        # real x: [Re z, Im z], z = [F.ravel(), A.ravel()] with A = F (C = F F^dag)
        z = np.concatenate([F.ravel(), F.ravel()]).astype(complex)
        xs.append(np.concatenate([z.real, z.imag]) + 1e-3 * rng.standard_normal(4 * N * r))
    for _ in range(restarts):
        xs.append(rng.standard_normal(4 * N * r))
    if not use_seeds:
        xs = xs[len(seeds_product(model.d, model.k)):]
    for x0 in xs:
        res = minimize(fg, x0, args=(model, N, r), jac=True, method='L-BFGS-B',
                       options={'maxiter': maxiter, 'gtol': 1e-12, 'ftol': 1e-15})
        if res.fun < best:
            best = res.fun
            F, A = unpack(res.x, N, r)
            bestC = F @ A.conj().T
    return (best, bestC) if return_C else best


def witness_W(t):
    """min over the product witnesses C_i = Pi_2 on copy i: ratio (1-2t_i) prod_{j!=i}(1-t_j)."""
    t = np.asarray(t, float)
    vals = []
    for i in range(len(t)):
        vals.append((1 - 2 * t[i]) * np.prod([1 - t[j] for j in range(len(t)) if j != i]))
    return min(vals)
