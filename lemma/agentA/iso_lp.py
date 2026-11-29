"""SOS of f^-_n MODULO the isotropy ideal (u.v = 0, |u| = |v|), i.e. z = u+iv, z^T z = 0.
By the n = 2 argument (A.md, Lemma 3) f^-_2 is of this type although it is not SOS.

Twirled over O(3)^n and U(1) (z -> e^{it} z) a certificate is
    f = <z(x)z| G2 |z(x)z> + <z(x)zbar| G0 |z(x)zbar> + c * |z^T z|^2 ... (ideal part)
with G2 = sum g2_tau E_tau, G0 = sum g0_tau E_tau, g >= 0, except that the coefficient of
E_{0..0} in G2 is free (adding (z^Tz)*conj(h) + c.c. with h O(3)^n-invariant = Omega_all).
Quartic forms are expressed in pairing patterns x in {A,B,C}^n of (zbar1, zbar2, z3, z4):
 A=(1-3)(2-4), B=(1-4)(2-3), C=(1-2)(3-4), modulo the global swap A<->B.
G2 (bra zz, ket zz): I->A, F->B, Omega->C.   G0 (bra z zbar, ket z zbar): I->A, Omega->B, F->C.
The target's coefficients are found by least squares on random evaluations (exact rank check).
usage: python iso_lp.py n
"""
import sys, itertools
import numpy as np
from scipy.optimize import linprog
from functools import reduce
from lib import Pmap

n = int(sys.argv[1]); N = 3 ** n
rng = np.random.default_rng(5)
K = lambda ms: reduce(np.kron, ms)
pats = list(itertools.product(range(3), repeat=n))   # 0=A,1=B,2=C
idx = {p: k for k, p in enumerate(pats)}
swapAB = lambda p: tuple({0: 1, 1: 0, 2: 2}[x] for x in p)
orbits = []; seen = set()
for p in pats:
    if p in seen: continue
    q = swapAB(p); seen |= {p, q}; orbits.append(p)
orb_of = {}
for k, p in enumerate(orbits):
    orb_of[p] = k; orb_of[swapAB(p)] = k
R = len(orbits)


def fold(vec):  # vec over pats -> orbit coefficients
    out = np.zeros(R)
    for k, p in enumerate(pats):
        out[orb_of[p]] += vec[k]
    return out

letters = 'abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ'


def eval_pattern(p, z):
    zt = z.reshape([3] * n); zb = zt.conj()
    L = [[None] * n for _ in range(4)]
    c = 0
    for i, x in enumerate(p):
        a, b = letters[c], letters[c + 1]; c += 2
        if x == 0: L[0][i], L[2][i], L[1][i], L[3][i] = a, a, b, b
        elif x == 1: L[0][i], L[3][i], L[1][i], L[2][i] = a, a, b, b
        else: L[0][i], L[1][i], L[2][i], L[3][i] = a, a, b, b
    expr = ','.join(''.join(l) for l in L) + '->'
    return np.einsum(expr, zb, zb, zt, zt).real

# per-site E_tau in {I,F,Omega} basis
E_IFO = [np.array([0, 0, 1/3]), np.array([.5, -.5, 0]), np.array([.5, .5, -1/3])]
mapG2 = np.zeros((3, 3)); mapG2[0, 0] = 1; mapG2[1, 1] = 1; mapG2[2, 2] = 1      # I->A,F->B,O->C
mapG0 = np.zeros((3, 3)); mapG0[0, 0] = 1; mapG0[2, 1] = 1; mapG0[1, 2] = 1      # I->A,F->C,O->B
taus = list(itertools.product(range(3), repeat=n))
colsG2 = []; colsG0 = []
for t in taus:
    colsG2.append(fold(K([mapG2 @ E_IFO[j] for j in t])))
    colsG0.append(fold(K([mapG0 @ E_IFO[j] for j in t])))
colsG2 = np.array(colsG2).T; colsG0 = np.array(colsG0).T

# target: f(u,v) = v^T P^-(uu^T) v, z = u + i v ; fit coefficients on orbits
M = 3 * R + 20
Ev = np.zeros((M, R)); fv = np.zeros(M)
for m in range(M):
    z = rng.standard_normal(N) + 1j * rng.standard_normal(N)
    u, v = z.real, z.imag
    fv[m] = v @ Pmap(np.outer(u, u), n, -1) @ v
    for k, p in enumerate(orbits):
        Ev[m, k] = eval_pattern(p, z)
sv = np.linalg.svd(Ev, compute_uv=False)
print('orbits', R, 'rank of evaluation matrix', np.sum(sv > 1e-9 * sv[0]))
coef, res, rk, _ = np.linalg.lstsq(Ev, fv, rcond=None)
print('fit residual', np.abs(Ev @ coef - fv).max())
# also check: are the G-columns consistent (evaluate one G2 column directly)?
# LP: colsG2 g2 + colsG0 g0 = coef + t*|z|^4 ... use margin relative to |z|^4 = A^n pattern?
# |u|^2|v|^2-like positive reference on isotropic z: |z|^4/4.  |z|^4 = pattern A^n.
ref = np.zeros(R); ref[orb_of[tuple([0] * n)]] = 1.0 / 4
T = len(taus)
A_eq = np.hstack([colsG2, colsG0, ref[:, None]])
free0 = taus.index(tuple([0] * n))
bounds = [(None, None) if k == free0 else (0, None) for k in range(T)] + [(0, None)] * T + [(None, 1)]
c = np.zeros(2 * T + 1); c[-1] = -1
r = linprog(c, A_eq=A_eq, b_eq=coef, bounds=bounds, method='highs')
print('n', n, 'status', r.status, 'margin t =', -r.fun if r.status == 0 else None)
# without the ideal (plain Hermitian SOS)
bounds2 = [(0, None)] * (2 * T) + [(None, 1)]
r2 = linprog(c, A_eq=A_eq, b_eq=coef, bounds=bounds2, method='highs')
print('   without ideal: status', r2.status, 'margin t =', -r2.fun if r2.status == 0 else None)
