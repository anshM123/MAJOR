"""SOS modulo isotropy PLUS induction blocks (P^sigma_k on k sites (x) twirled EB maps elsewhere),
for f^-_n.  Blocks are positive given EP_k.  Blocks are U(1)-averaged (phase of z) by
averaging over 5 phases, and fitted into the pattern basis of iso_lp.py.
usage: python iso_induct.py n kmin
"""
import sys, itertools
import numpy as np
from scipy.optimize import linprog
sys.argv_saved = list(sys.argv)
n = int(sys.argv[1]); kmin = int(sys.argv[2])
sys.argv = [sys.argv[0], str(n)]
import io, contextlib
buf = io.StringIO()
with contextlib.redirect_stdout(buf):
    import iso_lp as L   # builds orbits, cols, target coef

from lib import Es
def site_map(c):
    return sum(ci * Ei for ci, Ei in zip(c, Es))   # superop matrix on vec(row,col), index 3*r+c

def apply_tensor(ops, Y):
    n_ = len(ops)
    T = Y.reshape([3] * (2 * n_))
    for i, Mx in enumerate(ops):
        T = np.moveaxis(T, [i, n_ + i], [0, 1]); sh = T.shape
        T = (Mx @ T.reshape(9, -1)).reshape(sh)
        T = np.moveaxis(T, [0, 1], [i, n_ + i])
    return T.reshape(Y.shape)
phi = (2.5, -.5, -.5); psi = (.5, 1.5, .5)
rays = [(5., 0, 2), (5., 0, -1)]
blocks = []
for k in range(kmin, n):
    for sites in itertools.combinations(range(n), k):
        others = [i for i in range(n) if i not in sites]
        for sg in (1, -1):
            for ch in itertools.product(range(2), repeat=len(others)):
                A = []; B = []
                for i in range(n):
                    if i in sites: A.append(site_map(phi)); B.append(site_map(psi))
                    else: A.append(site_map(rays[ch[others.index(i)]])); B.append(site_map(rays[ch[others.index(i)]]))
                blocks.append((A, B, sg))
rng = np.random.default_rng(11)
R = L.R; Mpts = 3 * R + 20
Ev = np.zeros((Mpts, R)); Bv = np.zeros((Mpts, len(blocks)))
for m in range(Mpts):
    z = rng.standard_normal(L.N) + 1j * rng.standard_normal(L.N)
    for kk, p in enumerate(L.orbits):
        Ev[m, kk] = L.eval_pattern(p, z)
    for b, (A, B, sg) in enumerate(blocks):
        val = 0
        for j in range(5):
            zz = np.exp(2j * np.pi * j / 5) * z
            u, v = zz.real, zz.imag
            Y = np.outer(u, u)
            val += v @ (apply_tensor(A, Y) + sg * apply_tensor(B, Y)) @ v
        Bv[m, b] = val / 5
coefB, *_ = np.linalg.lstsq(Ev, Bv, rcond=None)
print('block fit residual', np.abs(Ev @ coefB - Bv).max())
T = len(L.taus)
A_eq = np.hstack([L.colsG2, L.colsG0, coefB, L.ref[:, None]])
free0 = L.taus.index(tuple([0] * n))
bounds = [(None, None) if k == free0 else (0, None) for k in range(T)] + [(0, None)] * (T + len(blocks)) + [(None, 1)]
c = np.zeros(A_eq.shape[1]); c[-1] = -1
r = linprog(c, A_eq=A_eq, b_eq=L.coef, bounds=bounds, method='highs')
print('n', n, 'kmin', kmin, 'blocks', len(blocks), 'status', r.status, 'margin t =', -r.fun if r.status == 0 else None)
