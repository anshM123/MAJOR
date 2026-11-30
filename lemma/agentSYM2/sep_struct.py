"""Try exact separable decompositions of Q_m from STRUCTURED product vectors (twirled)."""
import numpy as np, itertools, sys
from sepcone import build, blocks, profile, sym_basis
from scipy.optimize import linprog

def symvec(m, coeffs):
    """coeffs: dict occupation -> amplitude, in normalised occupation basis"""
    B = sym_basis(m); v = np.zeros(len(B), complex)
    for k, c in coeffs.items(): v[B.index(k)] = c
    return v / np.linalg.norm(v)

def prodvec(vs):
    out = np.array([1.0 + 0j])
    for v in vs: out = np.kron(out, v)
    return out

m = int(sys.argv[1])
Q, Cas, S1, D, N = build(m)
V, lab, keys = blocks(Q, Cas, S1)
nb = len(keys); d = np.bincount(lab, minlength=nb); qb = np.array([k[2] for k in keys]); r = d * qb
e = np.eye(3)
cands = {}
# range candidates: Dicke states and coherent-type
B = sym_basis(m)
ranges = {f'D{al}': symvec(m, {al: 1}) for al in B}
ranges['GHZ01'] = symvec(m, {(m, 0, 0): 1, (0, m, 0): 1})
ranges['GHZ012'] = symvec(m, {(m, 0, 0): 1, (0, m, 0): 1, (0, 0, m): 1})
if m == 2: ranges['Phi3'] = symvec(2, {(2,0,0):1,(0,2,0):1,(0,0,2):1})
# co-range candidates: product of basis / +- / Fourier vectors
loc = {'0': e[0], '1': e[1], '2': e[2], '+': (e[0] + e[1]) / np.sqrt(2), '-': (e[0] - e[1]) / np.sqrt(2)}
cor = {}
for w in itertools.product('012', repeat=m):
    cor[''.join(w)] = prodvec([loc[c] for c in w])
for w in itertools.product('01+-', repeat=m):
    cor[''.join(w)] = prodvec([loc[c] for c in w])
# entangled co-range: singlet / triplet on pairs
if m >= 2:
    sing = (np.kron(e[0], e[1]) - np.kron(e[1], e[0])) / np.sqrt(2)
    trip = (np.kron(e[0], e[1]) + np.kron(e[1], e[0])) / np.sqrt(2)
    phi = (np.kron(e[0], e[0]) + np.kron(e[1], e[1]) + np.kron(e[2], e[2])) / np.sqrt(3)
    for nm, v in [('S', sing), ('T', trip), ('F', phi)]:
        rest = list(itertools.product('012', repeat=m - 2))
        for w in rest[:9]:
            cor[nm + ''.join(w)] = prodvec([v] + [loc[c] for c in w])
names, cols = [], []
for ra, a in ranges.items():
    for co, b in cor.items():
        names.append((ra, co)); cols.append(profile(np.kron(a, b), V, lab, nb))
A = np.array(cols).T
res = linprog(np.zeros(A.shape[1]), A_eq=A, b_eq=r, bounds=(0, None), method='highs')
print('m', m, 'blocks', [(k[0], k[1], k[2], int(d[i])) for i, k in enumerate(keys)])
print('feasible with structured products:', res.status == 0)
if res.status == 0:
    for i in np.nonzero(res.x > 1e-10)[0]:
        print('  ', names[i], round(res.x[i], 8), np.round(cols[i], 6))
