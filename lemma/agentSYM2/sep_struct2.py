"""Exact-looking separable decompositions from structured products, batched profiles.
usage: python sep_struct2.py m [shift_on_e]"""
import numpy as np, itertools, sys
from sepcone import build, blocks, sym_basis
from scipy.optimize import linprog

m = int(sys.argv[1]); shift = float(sys.argv[2]) if len(sys.argv) > 2 else 0.0
Q, Cas, S1, D, N = build(m)
V, lab, keys = blocks(Q, Cas, S1)
nb = len(keys); d = np.bincount(lab, minlength=nb); qb = np.array([k[2] for k in keys])
for i, k in enumerate(keys):
    if k[1] == 0 and k[0] == m * (m - 1) // 2: qb[i] += shift
r = d * qb
e = np.eye(3); B = sym_basis(m)
def symvec(co):
    v = np.zeros(D, complex)
    for k, c in co.items(): v[B.index(k)] = c
    return v / np.linalg.norm(v)
w3 = np.exp(2j * np.pi / 3)
ranges = {f'D{al}': symvec({al: 1}) for al in B}
ranges['GHZ01'] = symvec({(m, 0, 0): 1, (0, m, 0): 1})
ranges['GHZ012'] = symvec({(m, 0, 0): 1, (0, m, 0): 1, (0, 0, m): 1})
ranges['GHZ01-'] = symvec({(m, 0, 0): 1, (0, m, 0): -1})
loc = {'0': e[0], '1': e[1], '2': e[2], '+': (e[0] + e[1]) / np.sqrt(2), '-': (e[0] - e[1]) / np.sqrt(2),
       'f': (e[0] + e[1] + e[2]) / np.sqrt(3), 'g': (e[0] + w3 * e[1] + w3 ** 2 * e[2]) / np.sqrt(3)}
pairs = {'S': (np.kron(e[0], e[1]) - np.kron(e[1], e[0])) / np.sqrt(2),
         'F': (np.kron(e[0], e[0]) + np.kron(e[1], e[1]) + np.kron(e[2], e[2])) / np.sqrt(3)}
trip = {'A': sum(np.sign(np.linalg.det(np.eye(3)[list(p)])) * np.kron(np.kron(e[p[0]], e[p[1]]), e[p[2]])
                 for p in itertools.permutations(range(3))) / np.sqrt(6)}
def pv(vs):
    out = np.array([1.0 + 0j])
    for v in vs: out = np.kron(out, v)
    return out
cor = {}
for w in itertools.combinations_with_replacement('012+-fg', m):
    cor[''.join(w)] = pv([loc[c] for c in w])
for nm, v in pairs.items():
    for w in itertools.combinations_with_replacement('012+-', m - 2):
        cor[nm + ''.join(w)] = pv([v] + [loc[c] for c in w])
if m >= 3:
    for w in itertools.combinations_with_replacement('012', m - 3):
        cor['A' + ''.join(w)] = pv([trip['A']] + [loc[c] for c in w])
if m >= 4:
    for w in itertools.combinations_with_replacement('012', m - 4):
        cor['SS' + ''.join(w)] = pv([pairs['S'], (np.kron(e[0], e[2]) - np.kron(e[2], e[0])) / np.sqrt(2)] + [loc[c] for c in w])
        cor['AS' + ''.join(w)] = pv([trip['A'], pairs['S']][:1] + [loc['0']] + [loc[c] for c in w]) if m - 4 >= 0 else None
names, X = [], []
for ra, a in ranges.items():
    for co, b in cor.items():
        if b is None: continue
        names.append((ra, co)); X.append(np.kron(a, b))
X = np.array(X).T
print(f'm={m} shift={shift}: {X.shape[1]} structured products', flush=True)
P = np.zeros((nb, X.shape[1]))
for st in range(0, X.shape[1], 2000):
    Y = V.T @ X[:, st:st + 2000]
    P[:, st:st + 2000] = np.array([np.bincount(lab, weights=np.abs(Y[:, j]) ** 2, minlength=nb) for j in range(Y.shape[1])]).T
res = linprog(np.ones(P.shape[1]), A_eq=P, b_eq=r, bounds=(0, None), method='highs')
print('feasible:', res.status == 0, flush=True)
if res.status == 0:
    for i in np.nonzero(res.x > 1e-10)[0]:
        print('  ', names[i], 'w =', round(res.x[i], 9), 'profile', np.round(P[:, i], 6).tolist())

# ---- exact-rational certificate on the LP support ----
from fractions import Fraction as Fr
import sympy as sp_
if res.status == 0:
    supp = list(np.nonzero(res.x > 1e-10)[0])
    Pr = [[Fr(float(P[b, i])).limit_denominator(200000) for i in supp] for b in range(nb)]
    err = max(abs(float(Pr[b][k]) - P[b, i]) for b in range(nb) for k, i in enumerate(supp))
    rr = [Fr(float(x)).limit_denominator(10 ** 7) for x in r]
    if shift: pass
    print(f'max |profile - rationalised| = {err:.2e}; target rationalised err = {max(abs(float(a)-b) for a,b in zip(rr,r)):.1e}')
    A = sp_.Matrix([[sp_.Rational(x.numerator, x.denominator) for x in row] for row in Pr])
    bvec = sp_.Matrix([sp_.Rational(x.numerator, x.denominator) for x in rr])
    # least-norm exact solve on the support (A may be non-square)
    sol, params = A.gauss_jordan_solve(bvec)
    sol = sol.subs({p: 0 for p in params})
    ok = all(v >= 0 for v in sol) and (A * sol - bvec).is_zero_matrix
    print('exact rational solve on support: residual zero and w >= 0 :', ok, '| free params set to 0:', len(params))
    print('exact weights:', [str(v) for v in sol])
