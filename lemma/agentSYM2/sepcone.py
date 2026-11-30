"""Separability of Q_m = (P_m (x) I) W^{(x)m} (P_m (x) I) across  H_R = Sym^m(C^3)  |  H_C = (C^3)^{(x)m}  (co-range lab).

Q_m commutes with the diagonal U(3) action and with S_m on H_C, and the commutant is multiplicity free, so
Q_m = sum_b q_b P_b over blocks b = (lambda, nu).  Twirling (over U(3) x S_m, which acts locally on R|C) maps product
states to separable invariant states, and an invariant operator is separable iff it is a nonnegative combination of
twirled product states:  T(|x><x|) = sum_b p_b(x)/d_b P_b,  p_b(x) = <x|P_b|x>,  x = a (x) b.
So:  Q_m separable  <=>  (d_b q_b)_b  in  cone{ (p_b(a(x)b))_b : a in Sym^m, b in H_C }.
Column generation: LP over sampled products; its dual gives Z = -sum y_b P_b; maximise y.p over products by
alternating eigen-steps. If no improving product exists, Z is an (invariant) entanglement witness for Q_m.

Vectorisation: C = sum X[alpha, w] |alpha><w|, x = vec(X) (row major), X = a b^T for a product.
"""
import numpy as np, itertools, sys
from math import factorial, comb
import scipy.sparse as sp
from scipy.optimize import linprog

S_VAL = 0.4


def mult(al):
    r = factorial(sum(al))
    for x in al: r //= factorial(x)
    return r


def sym_basis(m):
    return [(a, b, m - a - b) for a in range(m + 1) for b in range(m + 1 - a)]


def occ(w):
    return (w.count(0), w.count(1), w.count(2))


def build(m, s=S_VAL):
    B = sym_basis(m); D = len(B); bi = {t: i for i, t in enumerate(B)}
    words = list(itertools.product(range(3), repeat=m)); N = len(words)
    widx = {w: i for i, w in enumerate(words)}
    dim = D * N
    # Q = sum_J (-s)^{|J|} L_J^T L_J,  (Tr_J C)[zR, zC] = sum_{i_J} sum_alpha <zR,i_J|alpha> X[alpha, (zC,i_J)]
    Q = np.zeros((dim, dim))
    for j in range(m + 1):
        for J in itertools.combinations(range(m), j):
            Jc = [i for i in range(m) if i not in J]
            sub = {w: i for i, w in enumerate(itertools.product(range(3), repeat=m - j))}
            r, c, v = [], [], []
            for ia, al in enumerate(B):
                amp = 1 / np.sqrt(mult(al))
                for wR in words:                       # words of type al
                    if occ(wR) != al: continue
                    zR = tuple(wR[i] for i in Jc); iJ = tuple(wR[i] for i in J)
                    for zC in itertools.product(range(3), repeat=m - j):
                        wC = [0] * m
                        for k, i in enumerate(Jc): wC[i] = zC[k]
                        for k, i in enumerate(J): wC[i] = iJ[k]
                        r.append(sub[zR] * len(sub) + sub[zC]); c.append(ia * N + widx[tuple(wC)]); v.append(amp)
            L = sp.csr_matrix((v, (r, c)), shape=(len(sub) ** 2, dim))
            Q += (-s) ** j * (L.T @ L).toarray()
    # U(3) Casimir of X -> E_R X - X E_C
    def dGamma_sym(a, b):
        M = np.zeros((D, D))
        for ib, be in enumerate(B):
            if be[b] == 0: continue
            al = list(be); al[b] -= 1; al[a] += 1; al = tuple(al)
            # E_ab |be> = sqrt(be_b (al_a)) |al>  (normalised occupation basis); for a == b: be_a
            M[bi[al], ib] += np.sqrt(be[b] * (be[a] + 1)) if a != b else be[a]
        return M
    def dGamma_full(a, b):
        r, c, v = [], [], []
        for iw, w in enumerate(words):
            for k in range(m):
                if w[k] == b:
                    ww = list(w); ww[k] = a; r.append(widx[tuple(ww)]); c.append(iw); v.append(1.0)
        return sp.csr_matrix((v, (r, c)), shape=(N, N)).toarray()
    Cas = np.zeros((dim, dim))
    G = {}
    for a in range(3):
        for b in range(3):
            G[(a, b)] = np.kron(dGamma_sym(a, b), np.eye(N)) - np.kron(np.eye(D), dGamma_full(a, b).T)
    for a in range(3):
        for b in range(3):
            Cas += G[(a, b)] @ G[(b, a)]
    # S_m content sum on co-range: X -> X pi^T summed over transpositions
    S1 = np.zeros((N, N))
    for i in range(m):
        for k in range(i):
            for iw, w in enumerate(words):
                ww = list(w); ww[i], ww[k] = ww[k], ww[i]; S1[widx[tuple(ww)], iw] += 1
    S1 = np.kron(np.eye(D), S1)
    return Q, Cas, S1, D, N


def blocks(Q, Cas, S1, seed=0):
    rng = np.random.default_rng(seed)
    c = rng.standard_normal(3)
    M = c[0] * Q + c[1] * Cas / 50 + c[2] * S1 / 10
    ev, V = np.linalg.eigh((M + M.T) / 2)
    labels = []; keys = []
    i = 0; lab = np.zeros(len(ev), int)
    while i < len(ev):
        k = i
        while k + 1 < len(ev) and abs(ev[k + 1] - ev[i]) < 1e-8: k += 1
        v = V[:, i]
        key = (round(v @ S1 @ v), round(v @ Cas @ v), round(float(v @ Q @ v), 10))
        keys.append(key); lab[i:k + 1] = len(keys) - 1; i = k + 1
    return V, lab, keys


def profile(x, V, lab, nb):
    y = V.T @ x
    return np.bincount(lab, weights=np.abs(y) ** 2, minlength=nb)


def maximise(Y, D, N, rng, iters=200, starts=20):
    """max over unit a (D), b (N) of <a(x)b|Y|a(x)b>, Y real symmetric (dim D*N), complex vectors allowed."""
    best = -np.inf; bx = None
    Y4 = Y.reshape(D, N, D, N)
    for st in range(starts):
        b = rng.standard_normal(N) + 1j * rng.standard_normal(N); b /= np.linalg.norm(b)
        val = None
        for it in range(iters):
            Ma = np.einsum('i,aibj,j->ab', b.conj(), Y4, b)
            ea, va = np.linalg.eigh((Ma + Ma.conj().T) / 2); a = va[:, -1]
            Mb = np.einsum('a,aibj,b->ij', a.conj(), Y4, a)
            eb, vb = np.linalg.eigh((Mb + Mb.conj().T) / 2); b = vb[:, -1]
            if val is not None and abs(eb[-1] - val) < 1e-13: val = eb[-1]; break
            val = eb[-1]
        if val > best: best = val; bx = np.kron(a, b)
    return best, bx


def run(m, ncol0=400, rounds=60, seed=1):
    rng = np.random.default_rng(seed)
    Q, Cas, S1, D, N = build(m)
    print(f"m={m}: dim {D}x{N}; lambda_min(Q) = {np.linalg.eigvalsh(Q)[0]:+.3e}", flush=True)
    V, lab, keys = blocks(Q, Cas, S1)
    nb = len(keys); d = np.bincount(lab, minlength=nb)
    qb = np.array([k[2] for k in keys])
    r = d * qb
    print(f"  {nb} blocks; (content, Cas, q, dim):", [(k[0], k[1], k[2], int(d[i])) for i, k in enumerate(keys)], flush=True)
    cols = []
    for _ in range(ncol0):
        a = rng.standard_normal(D) + 1j * rng.standard_normal(D); b = rng.standard_normal(N) + 1j * rng.standard_normal(N)
        x = np.kron(a / np.linalg.norm(a), b / np.linalg.norm(b)); cols.append(profile(x, V, lab, nb))
    for rd in range(rounds):
        A = np.array(cols).T; k = A.shape[1]
        # min sum slack  s.t. A w + sp - sm = r
        c = np.concatenate([np.zeros(k), np.ones(2 * nb)])
        Aeq = np.hstack([A, np.eye(nb), -np.eye(nb)])
        res = linprog(c, A_eq=Aeq, b_eq=r, bounds=(0, None), method='highs')
        y = res.eqlin.marginals          # dual of equality constraints
        Y = (V * y[lab]) @ V.T
        best, bx = maximise(Y, D, N, rng)
        print(f"  round {rd}: LP residual {res.fun:.3e}; best reduced gain {best:+.3e}; cols {k}", flush=True)
        if res.fun < 1e-9:
            print("  => SEPARABLE (numerical): Q is a nonneg. combination of twirled products", flush=True)
            return 'sep', res, keys, cols
        if best <= 1e-9:
            print(f"  => NOT SEPARABLE (numerical): witness Z = -sum y_b P_b, Tr(ZQ) = {-(r @ y):+.4e}; y = {np.round(y, 6)}", flush=True)
            return 'ent', y, keys, d
        cols.append(profile(bx, V, lab, nb))
        for _ in range(5):
            _, bx2 = maximise(Y, D, N, rng, starts=3); cols.append(profile(bx2, V, lab, nb))
    return 'undecided', None, keys, None


if __name__ == '__main__':
    for m in map(int, sys.argv[1:]):
        run(m)
