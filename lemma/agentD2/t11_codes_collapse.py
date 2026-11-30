"""T11: (1) two-sided string-code formula and the distance-parity collapse; (2) (ii) for Sym^3; (3) a d > m/2 code at m = 4.
(1) For a string code S (local ONBs) with min distance d > m/2 and every C on H_R (x) span S:
    q_n(C) = sum_{s != r} 2^{-|A(s,r)|} q_R(C_sr) + 2^{-m} sum_{s,s'} (-1)^{d(s,s')} Re b_R(C_ss, C_s's')
  and, for an injective tau: S -> [3]^g with d_K(tau s, tau s') = d(s,s') mod 2, d_K <= d (and tau(S) with singleton
  off-diagonal classes),  q_n(C) = 2^{g-m} q_{R+g}(iota C iota^*) + sum_{s != r} (2^{d-m} - 2^{d_K-m}) q_R(C_sr)."""
import numpy as np, itertools
from d2lib import *
from advlib import adv_min

rng = np.random.default_rng(31)
e = np.eye(3)
def sv(s): return kron_all([e[c] for c in s])
def ham(a, b): return sum(x != y for x, y in zip(a, b))

def check_code(code, tau_map, r):
    m = len(code[0]); g = len(tau_map[code[0]]); n = r + m
    DR = 3 ** r
    Bc = np.array([sv(s) for s in code]).T
    BK = np.array([sv(tau_map[s]) for s in code]).T
    k = len(code)
    Z = rand_c((DR * k, DR * k), rng)          # arbitrary operator on H_R (x) span S (any rank)
    C = np.kron(np.eye(DR), Bc) @ Z @ np.kron(np.eye(DR), Bc).T
    CK = np.kron(np.eye(DR), BK) @ Z @ np.kron(np.eye(DR), BK).T
    Zb = Z.reshape(DR, k, DR, k)
    lhs = q(C, (3,) * n)
    form = 0; coll = 2.0 ** (g - m) * q(CK, (3,) * (r + g))
    dimsR = (3,) * r
    qR = (lambda X: q(X, dimsR)) if r else (lambda X: abs(X[0, 0]) ** 2)
    bR = (lambda X, Y: b(X, Y, dimsR)) if r else (lambda X, Y: np.conj(X[0, 0]) * Y[0, 0])
    for i, s in enumerate(code):
        for j, t in enumerate(code):
            Csr = Zb[:, i, :, j]
            if i != j:
                d = ham(s, t); dK = ham(tau_map[s], tau_map[t])
                form += 2.0 ** (d - m) * qR(Csr)
                coll += (2.0 ** (d - m) - 2.0 ** (dK - m)) * qR(Csr)
    for i, s in enumerate(code):
        for j, t in enumerate(code):
            form += 2.0 ** (-m) * (-1) ** ham(s, t) * np.real(bR(Zb[:, i, :, i], Zb[:, j, :, j]))
    return lhs, form, coll

print('(1) string-code formula and distance-parity collapse (random C of full rank):')
tests = [
    ('GHZ_3(3) -> 1 qutrit', [(0, 0, 0), (1, 1, 1), (2, 2, 2)], {(0, 0, 0): (0,), (1, 1, 1): (1,), (2, 2, 2): (2,)}),
    ('GHZ_3(4) -> 2 qutrits', [(j,) * 4 for j in range(3)], {(j,) * 4: (j, j) for j in range(3)}),
    ('{000,111,012} -> {00,10,22}', [(0, 0, 0), (1, 1, 1), (0, 1, 2)], {(0, 0, 0): (0, 0), (1, 1, 1): (1, 0), (0, 1, 2): (2, 2)}),
    ('{00000,11100,22211} -> 1 qutrit', [(0,) * 5, (1, 1, 1, 0, 0), (2, 2, 2, 1, 1)], {(0,) * 5: (0,), (1, 1, 1, 0, 0): (1,), (2, 2, 2, 1, 1): (2,)}),
]
for name, code, tm in tests:
    for r in [0, 1]:
        if len(code[0]) + r > 5: continue
        lhs, form, coll = check_code(code, tm, r)
        print('  %-34s |R|=%d  q=%.6f  formula diff %.1e  collapse diff %.1e' % (name, r, lhs, abs(lhs - form), abs(lhs - coll)))

# adversarial EP on the weight-2 code {000,111,012} (two-sided and one-sided), |R| = 1
code = [(0, 0, 0), (1, 1, 1), (0, 1, 2)]
B = np.array([sv(s) for s in code]).T.astype(complex)
for r in [0, 1]:
    n = 3 + r; dd = (3,) * n; BR = np.kron(np.eye(3 ** r), B); Q = BR @ BR.conj().T
    print('  {000,111,012} |R|=%d: one-sided gap min %.2e, one-sided q min %.2e, two-sided q min %.2e, two-sided RANK-3 q min %.3f'
          % (r, adv_min(BR, dd, Q=Q, nst=4, rng=rng), adv_min(BR, dd, nst=4, rng=rng), adv_min(BR, dd, BC=BR, nst=4, rng=rng),
             adv_min(BR, dd, BC=BR, nst=4, rng=rng, rank=3)), flush=True)

# (2) Sym^3: (ii) and one-sided gap
import math
def sym_basis(m):
    D = 3 ** m; P = np.zeros((D, D))
    for perm in itertools.permutations(range(m)):
        for idx in itertools.product(range(3), repeat=m):
            P[np.ravel_multi_index(tuple(idx[perm[i]] for i in range(m)), (3,) * m), np.ravel_multi_index(idx, (3,) * m)] += 1
    w, V = np.linalg.eigh(P / math.factorial(m)); return V[:, w > 0.5].astype(complex)
Bs = sym_basis(3)
for r in [0, 1]:
    n = 3 + r; dd = (3,) * n; BR = np.kron(np.eye(3 ** r), Bs); Q = BR @ BR.conj().T
    print('(2) Sym^3 |R|=%d: adm %.1e  one-sided gap min %.2e  one-sided q min %.2e  two-sided q min %.2e' %
          (r, admissibility(Bs, (3,) * 3), adv_min(BR, dd, Q=Q, nst=3, rng=rng), adv_min(BR, dd, nst=3, rng=rng),
           adv_min(BR, dd, BC=BR, nst=3, rng=rng)), flush=True)

# (3) a random code with d >= 3 at m = 4 (thick at every copy if possible)
while True:
    cand = [tuple(rng.integers(0, 3, 4)) for _ in range(4)]
    if min(ham(a, b) for a, b in itertools.combinations(cand, 2)) >= 3 and all(len(set(c[s] for c in cand)) == 3 for s in range(4)):
        break
B = np.array([sv(s) for s in cand]).T.astype(complex)
print('(3) code', cand, 'adm %.1e' % admissibility(B, (3,) * 4),
      'one-sided gap min %.2e' % adv_min(B, (3,) * 4, Q=B @ B.T, nst=4, rng=rng),
      'one-sided q min %.2e' % adv_min(B, (3,) * 4, nst=4, rng=rng), flush=True)
