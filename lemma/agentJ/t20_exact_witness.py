"""Exact (sympy) check of the lambda_+ witness and of the product-slice formula."""
import sympy as sp, itertools
I = sp.I
def kron3(a, b, c): return [a[i] * b[j] * c[k] for i in range(3) for j in range(3) for k in range(3)]
w = [1 / sp.sqrt(2), I / sp.sqrt(2), 0]; e = [0, 0, 1]; v = [0, 1 / sp.sqrt(2), I / sp.sqrt(2)]
conj = lambda x: [sp.conjugate(t) for t in x]
th = sp.Symbol('theta', real=True)
z = [p + sp.exp(I * th) * q for p, q in zip(kron3(w, e, conj(v)), kron3(e, conj(w), v))]
N = 3; d = 3
idx = list(itertools.product(range(3), repeat=3))
# J = -i (P_z - P_zbar) = 2 Im(z z^dagger) (real skew)
J = {}
for a, A in enumerate(idx):
    for b, B in enumerate(idx):
        J[(A, B)] = sp.simplify(sp.expand(-I * (z[a] * sp.conjugate(z[b]) - sp.conjugate(z[a]) * z[b])))
def entry(X, A, B): return X.get((A, B), 0)
# open site = last index. Old-site q-form on operators of 2 sites: q(X,Y) = sum_K (-1/2)^|K| <Tr_K X, Tr_K Y>
old = list(itertools.product(range(3), repeat=2))
def blk(a, b):  # J_ab as dict over old indices
    return {(A, B): entry(J, A + (a,), B + (b,)) for A in old for B in old}
def ptr(X, K):
    out = {}
    for (A, B), val in X.items():
        if val == 0: continue
        if all(A[s] == B[s] for s in K):
            key = (tuple(A[s] for s in range(2) if s not in K), tuple(B[s] for s in range(2) if s not in K))
            out[key] = out.get(key, 0) + val
    return out
def q(X, Y):
    tot = 0
    for r in range(3):
        for K in itertools.combinations(range(2), r):
            a, b = ptr(X, K), ptr(Y, K)
            tot += sp.Rational(-1, 2) ** r * sum(a[k] * b.get(k, 0) for k in a)
    return sp.simplify(tot)
Jab = {(a, b): blk(a, b) for a in range(3) for b in range(3)}
add = lambda X, Y, c=1: {k: X.get(k, 0) + c * Y.get(k, 0) for k in set(X) | set(Y)}
T = add(add(Jab[0, 0], Jab[1, 1]), Jab[2, 2])
Qab = {(a, b, c, d): q(Jab[a, b], Jab[c, d]) for a in range(3) for b in range(3) for c in range(3) for d in range(3)}
TrQ = sum(Qab[a, b, a, b] for a in range(3) for b in range(3))
OQO = sum(Qab[a, a, c, c] for a in range(3) for c in range(3))
pairs = [(1, 2), (2, 0), (0, 1)]
R = sp.Matrix(3, 3, lambda c, dd: sp.simplify((Qab[pairs[c] + pairs[dd]] - Qab[pairs[c][::-1] + pairs[dd]] - Qab[pairs[c] + pairs[dd][::-1]] + Qab[pairs[c][::-1] + pairs[dd][::-1]]) / 4))
c1 = 2 * R.trace(); q3 = sp.simplify(TrQ - OQO / 2); s = sp.simplify(q3 - c1)
print('q_3(J) =', q3, '  c1 =', sp.simplify(c1), '  s =', s, '  R =', R)
