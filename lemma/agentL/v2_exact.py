"""Exact (integer/rational) check of Faisal Lemma 3, conditions (2a)-(2d), d=8.
All matrices are scaled by 40 so they are integer. PSD is checked by exact
symmetric Gaussian elimination (Fractions) on the U(1)^d charge blocks;
off-block entries are checked to vanish exactly."""
import numpy as np, itertools, sys
from fractions import Fraction
from collections import defaultdict

d = int(sys.argv[1]) if len(sys.argv) > 1 else 8
D = d**4
perms = sorted(itertools.permutations(range(4)))
m = [88, 77, 16, 24, 24, 16, 380, 40, -288, 128, -525, 760, -288, -525,
     884, -876, 612, -756, 128, 760, -876, 2060, -756, -172]
idx = np.array(list(itertools.product(range(d), repeat=4)))  # rows of basis labels

def lin(a):
    return ((a[:, 0]*d + a[:, 1])*d + a[:, 2])*d + a[:, 3]

def Uperm(pi):
    M = np.zeros((D, D), dtype=np.int64)
    r = idx[:, list(pi)]
    M[lin(r), lin(idx)] = 1
    return M

def ptrans(M, sl):
    T = M.reshape((d,)*8); ax = list(range(8))
    for s in sl: ax[s], ax[s+4] = ax[s+4], ax[s]
    return np.ascontiguousarray(T.transpose(ax)).reshape(D, D)

Q40 = np.zeros((D, D), dtype=np.int64)
for mp, p in zip(m, perms):
    Q40 += mp * ptrans(Uperm(p), [1])
F = np.zeros((d*d, d*d), dtype=np.int64)
for i in range(d):
    for j in range(d): F[i*d+j, j*d+i] = 1
uu = np.zeros(d*d, dtype=np.int64); uu[[i*d+i for i in range(d)]] = 1
JL = 5*np.eye(d*d, dtype=np.int64) - 3*F
JM = 18*np.eye(d*d, dtype=np.int64) + 37*np.outer(uu, uu)
J40 = 40*np.kron(JL, JM).reshape((d,)*8).transpose(0, 2, 1, 3, 4, 6, 5, 7).reshape(D, D)
assert (Q40 == Q40.T).all()

def charge(lbl, flip):
    c = [0]*d
    for s, x in enumerate(lbl):
        c[x] += (1 if s in flip else -1)
    return tuple(c)

def psd_exact(A):
    A = [[Fraction(int(x)) for x in row] for row in A]
    n = len(A)
    for k in range(n):
        p = A[k][k]
        if p < 0: return False, k
        if p == 0:
            if any(A[k][j] != 0 for j in range(k, n)): return False, k
            continue
        for i in range(k+1, n):
            if A[i][k] != 0:
                f = A[i][k] / p
                for j in range(k+1, n):
                    A[i][j] -= f*A[k][j]
    return True, None

def check(name, M, flip):
    groups = defaultdict(list)
    for t, lbl in enumerate(idx): groups[charge(lbl, flip)].append(t)
    lab = np.zeros(D, dtype=np.int64)
    for g, (k, v) in enumerate(groups.items()): lab[v] = g
    off = M[lab[:, None] != lab[None, :]]
    assert (off == 0).all(), name + ": nonzero off-block entries"
    sizes = defaultdict(int); ok = True
    for k, v in groups.items():
        sizes[len(v)] += 1
        r, _ = psd_exact(M[np.ix_(v, v)])
        ok &= r
        if not r: print(name, "FAILS on block", k); break
    print(name, "PSD exact:", ok, "block sizes:", dict(sizes))
    return ok

check("40(J+Q)", J40 + Q40, flip={1})
check("40(J-Q)", J40 - Q40, flip={1})
QG = ptrans(Q40, [0, 1])
check("40 Q^Gin", QG, flip={0})
u_in = np.zeros(d*d, dtype=np.int64); u_in[[i*d+i for i in range(d)]] = 1
R = (J40 - Q40).reshape(d*d, d*d, d*d, d*d)
res = np.einsum('abcd,c->abd', R, u_in)
print("(2d) exact: (J-Q)(u x I) == 0 :", (res == 0).all())
