"""T7: adversarial tests at n = 2, 3, 4 of the one-sided compression q(C) >= q(CQ) (Q = projector of the
co-range onto H_R (x) S) and of q(C) >= 0 itself, for rank-2 C with range in H_R (x) S and ARBITRARY co-range."""
import numpy as np, itertools, sys
from d2lib import *
from advlib import adv_min

rng = np.random.default_rng(11)
e = np.eye(3)
F = np.zeros((9, 9))
for i in range(3):
    for j in range(3):
        F[3 * j + i, 3 * i + j] = 1
w, V = np.linalg.eigh(F)
Bsym = V[:, w > 0].astype(complex); Balt = V[:, w < 0].astype(complex)

def blocks():
    out = []
    for m in [2, 3]:
        out.append(('GHZ3', m, np.array([kron_all([e[j]] * m) for j in range(3)]).T.astype(complex)))
        A = e + 0.3 * rand_c((3, 3), rng); A = A / np.linalg.norm(A, axis=0)
        out.append(('nonorth rep code', m, orth(np.array([kron_all([A[:, j]] * m) for j in range(3)]).T)))
        u, v = rand_c(3, rng), rand_c(3, rng)
        out.append(('span{u^m,v^m}', m, orth(np.array([kron_all([u] * m), kron_all([v] * m)]).T)))
        out.append(('random plane', m, orth(rand_c((3 ** m, 2), rng))))
    out.append(('Alt^2', 2, Balt)); out.append(('Sym^2', 2, Bsym))
    try:
        out.append(('found adm. plane', 3, np.load('adm_m3_k2_s1_0_pol.npy')))
    except FileNotFoundError:
        pass
    return out

nmax = int(sys.argv[1]) if len(sys.argv) > 1 else 4
for name, m, B in blocks():
    for r in range(0, nmax - m + 1):
        n = r + m; dims = (3,) * n
        BR = np.kron(np.eye(3 ** r), B)
        Q = BR @ BR.conj().T
        nst = 6 if n <= 3 else 3
        gap = adv_min(BR, dims, Q=Q, c=1.0, nst=nst, rng=rng)
        val = adv_min(BR, dims, nst=nst, rng=rng)
        print('%-18s m=%d |R|=%d n=%d  adm %.1e   min[q(C)-q(CQ)]/|C|^2 = %+.4f   min q(C)/|C|^2 = %+.5f'
              % (name, m, r, n, admissibility(B, (3,) * m), gap, val), flush=True)
