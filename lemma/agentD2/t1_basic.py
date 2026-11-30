"""T1: library checks, re-derivation of the one-sided Theorem-D identity, admissibility of candidate S."""
import numpy as np, itertools
from d2lib import *

rng = np.random.default_rng(1)
e = np.eye(3)

# 1. q vs definition
for dims in [(3,), (3, 3), (3, 3, 3), (2, 3, 4)]:
    D = int(np.prod(dims))
    C = rand_c((D, D), rng)
    print('q check', dims, abs(q(C, dims) - q_subsets(C, dims)))

# 2. one-sided identity (Theorem D, item 409): block = last m copies, rest R = first r copies
def ghz_basis(m):
    return np.array([kron_all([e[j]] * m) for j in range(3)]).T

for (r, m) in [(1, 2), (1, 3), (2, 2), (0, 3), (1, 4)]:
    dims = (3,) * (r + m)
    DR, DB = 3 ** r, 3 ** m
    G = ghz_basis(m)
    # random rank-2 C with range in H_R (x) GHZ
    U = np.kron(np.eye(DR), G) @ rand_c((DR * 3, 2), rng)
    V = rand_c((DR * DB, 2), rng)
    C = U @ V.conj().T
    PV = np.kron(np.eye(DR), G @ G.T)
    lhs = q(C, dims)
    rhs = q(C @ PV, dims)
    for j in range(3):
        for w in itertools.product(range(3), repeat=m):
            if len(set(w)) == 1:
                continue
            A = sum(1 for s in range(m) if w[s] == j)
            bra = kron_all([e[j]] * m)
            ket = kron_all([e[x] for x in w])
            # contract the block: <j..j| C |w>, operator on H_R
            Cb = C.reshape(DR, DB, DR, DB)
            leaf = np.einsum('b,abcd,d->ac', bra.conj(), Cb, ket)
            rhs += 2.0 ** (-A) * (q(leaf, (3,) * r) if r > 0 else abs(leaf[0, 0]) ** 2)
    print('one-sided identity r=%d m=%d: lhs %.6f rhs %.6f diff %.1e' % (r, m, lhs, rhs, abs(lhs - rhs)))

# 3. admissibility of candidates
def report(name, B, dims):
    print('%-48s dim %2d  ||(i)-map|| = %.3e' % (name, B.shape[1], admissibility(B, dims)))

for m in [2, 3, 4]:
    report('GHZ_3(m=%d)' % m, ghz_basis(m), (3,) * m)
# copy-dependent orthonormal bases
for m in [2, 3]:
    Us = [orth(rand_c((3, 3), rng)) for _ in range(m)]
    B = np.array([kron_all([Us[s][:, j] for s in range(m)]) for j in range(3)]).T
    report('GHZ_3 copy-dependent ONB (m=%d)' % m, B, (3,) * m)
# non-orthogonal repetition codes span{a_j^{(x)m}}
for m in [2, 3]:
    for eps in [0.05, 0.3]:
        A = e + eps * rand_c((3, 3), rng)
        A = A / np.linalg.norm(A, axis=0)
        B = np.array([kron_all([A[:, j]] * m) for j in range(3)]).T
        report('non-orth rep code m=%d eps=%.2f' % (m, eps), B, (3,) * m)
        B2 = B[:, :2]
        report('non-orth 2-string code m=%d eps=%.2f' % (m, eps), B2, (3,) * m)
# two-dim: span{u^m, v^m}
for m in [2, 3, 4]:
    u = rand_c(3, rng); v = rand_c(3, rng)
    B = np.array([kron_all([u] * m), kron_all([v] * m)]).T
    report('span{u^m, v^m} generic (m=%d)' % m, B, (3,) * m)
    B = np.array([kron_all([rand_c(3, rng) for _ in range(m)]), kron_all([rand_c(3, rng) for _ in range(m)])]).T
    report('span of two generic product vectors (m=%d)' % m, B, (3,) * m)
# symmetric / antisymmetric
def sym_basis(m, sign):
    D = 3 ** m
    P = np.zeros((D, D))
    for perm in itertools.permutations(range(m)):
        par = 1
        # parity
        p = list(perm)
        for i in range(m):
            for j in range(i + 1, m):
                if p[i] > p[j]:
                    par = -par
        Pm = np.zeros((D, D))
        for idx in itertools.product(range(3), repeat=m):
            src = np.ravel_multi_index(idx, (3,) * m)
            dst = np.ravel_multi_index(tuple(idx[p[i]] for i in range(m)), (3,) * m)
            Pm[dst, src] = 1
        P += (par if sign < 0 else 1) * Pm
    import math; P /= math.factorial(m)
    w, V = np.linalg.eigh(P / max(np.abs(np.linalg.eigvalsh(P))))
    return V[:, w > 0.5].astype(complex)

for m in [2, 3]:
    report('Sym^%d(C^3)' % m, sym_basis(m, +1), (3,) * m)
    report('Alt^%d(C^3)' % m, sym_basis(m, -1), (3,) * m)
Om = kron_all([e[0], e[0]]) + kron_all([e[1], e[1]]) + kron_all([e[2], e[2]])
report('span{Omega} (m=2)', Om[:, None], (3, 3))
report('span{Omega (x) |0>} (m=3)', np.kron(Om, e[0])[:, None], (3, 3, 3))
for m, k in [(2, 2), (2, 3), (3, 2), (3, 3)]:
    report('random S (m=%d,k=%d)' % (m, k), orth(rand_c((3 ** m, k), rng)), (3,) * m)
