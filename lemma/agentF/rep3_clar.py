"""Direct Clarabel interface for the three-replica relaxation (memory-light; needed at n = 5).
usage: python3 rep3_clar.py n [zzzb|zzz|all]
Variables x (orbit moments).  Equalities: normalisation, isotropy zeros (and optional pins).
PSD blocks in Clarabel's svec convention (upper triangle, column-major, off-diagonals * sqrt 2)."""
import numpy as np, sys, time
import scipy.sparse as sp
import clarabel
from rep3 import Relax


def solve_clarabel(R, keep=lambda bl: True, pins=None, obj=None, verbose=False, eps=1e-9):
    nx = R.norb
    rowsA, b, cones = [], [], []
    # equalities
    E = [(R.norm_orb, 1.0)] + [(o, 0.0) for o in R.zero_orbits] + (list(pins.items()) if pins else [])
    Aeq = np.zeros((len(E), nx)); beq = np.zeros(len(E))
    for r, (o, v) in enumerate(E):
        Aeq[r, o] = 1; beq[r] = v
    rowsA.append(sp.csr_matrix(Aeq)); b.append(beq); cones.append(clarabel.ZeroConeT(len(E)))
    kept = []
    for bl in R.blocks:
        if not keep(bl):
            continue
        bname, lam, size, pairs, rows = bl
        # order (a,c), a<=c, column-major upper triangle: sort by (c, a)
        order = sorted(range(len(pairs)), key=lambda r: (pairs[r][1], pairs[r][0]))
        scale = np.array([1.0 if pairs[r][0] == pairs[r][1] else np.sqrt(2) for r in order])
        Ablk = -(rows[order] * scale[:, None])
        rowsA.append(sp.csr_matrix(Ablk)); b.append(np.zeros(len(order)))
        if size == 1:
            cones.append(clarabel.NonnegativeConeT(1))
        else:
            cones.append(clarabel.PSDTriangleConeT(size))
        kept.append(bl)
    A = sp.vstack(rowsA).tocsc()
    bb = np.concatenate(b)
    q = R.obj.copy() if obj is None else obj
    P = sp.csc_matrix((nx, nx))
    st = clarabel.DefaultSettings()
    st.verbose = verbose
    st.tol_gap_abs = eps; st.tol_gap_rel = eps; st.tol_feas = eps
    st.max_iter = 400
    s = clarabel.DefaultSolver(P, q, A, bb, cones, st)
    sol = s.solve()
    return sol, kept


if __name__ == '__main__':
    n = int(sys.argv[1])
    which = sys.argv[2] if len(sys.argv) > 2 else 'all'
    t0 = time.time()
    R = Relax(n)
    keep = (lambda bl: True) if which == 'all' else (lambda bl: bl[0] == which)
    sol, kept = solve_clarabel(R, keep, verbose=True)
    print('n=%d blocks=%s : status %s  primal %.6e  dual %.6e  (%.0fs)' % (
        n, which, sol.status, sol.obj_val, sol.obj_val_dual, time.time() - t0))
    np.save('rep3_x_n%d_%s.npy' % (n, which), np.array(sol.x))
