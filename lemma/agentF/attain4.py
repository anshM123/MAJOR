"""Is the n = 4 degree-6 dual optimum attained?  Track the size of the dual PSD matrices as tolerance tightens,
and the bounded-trace dual value kappa(T) (dual of: min Q + T * max(0, -lambda_min) ...) via primal
 min Q(x) s.t. G_b(x) + t I >= 0, with penalty T * t."""
import numpy as np, sys
import scipy.sparse as sp, clarabel
from rep3 import Relax
from rep3_clar import solve_clarabel
R = Relax(4)
keep = lambda bl: bl[0] == 'zzzb'
for eps in [1e-6, 1e-7, 1e-8, 1e-9, 1e-10]:
    sol, kept = solve_clarabel(R, keep, eps=eps)
    z = np.array(sol.z)
    print('eps %.0e: status %s primal %+.3e dual %+.3e  |dual PSD part|_1 = %.3e' % (
        eps, sol.status, sol.obj_val, sol.obj_val_dual, np.abs(z[1 + len(R.zero_orbits):]).sum()), flush=True)

# bounded dual: min Q + T t  s.t.  G_b + t I >= 0 (t >= 0); value -> kappa(T)
def bounded(T):
    nx = R.norb + 1
    E = [(R.norm_orb, 1.0)] + [(o, 0.0) for o in R.zero_orbits]
    Aeq = np.zeros((len(E), nx)); beq = np.zeros(len(E))
    for r, (o, v) in enumerate(E):
        Aeq[r, o] = 1; beq[r] = v
    As, bs, cones = [sp.csr_matrix(Aeq)], [beq], [clarabel.ZeroConeT(len(E))]
    t = np.zeros((1, nx)); t[0, -1] = -1
    As.append(sp.csr_matrix(t)); bs.append(np.zeros(1)); cones.append(clarabel.NonnegativeConeT(1))
    for bl in R.blocks:
        if not keep(bl): continue
        b, lam, size, pairs, rows = bl
        order = sorted(range(len(pairs)), key=lambda r: (pairs[r][1], pairs[r][0]))
        sc = np.array([1.0 if pairs[r][0] == pairs[r][1] else np.sqrt(2) for r in order])
        dg = np.array([[-1.0 if pairs[r][0] == pairs[r][1] else 0.0] for r in order])
        As.append(sp.csr_matrix(np.hstack([-(rows[order] * sc[:, None]), dg]))); bs.append(np.zeros(len(order)))
        cones.append(clarabel.NonnegativeConeT(1) if size == 1 else clarabel.PSDTriangleConeT(size))
    q = np.concatenate([R.obj, [T]])
    st = clarabel.DefaultSettings(); st.verbose = False
    st.tol_gap_abs = st.tol_gap_rel = st.tol_feas = 1e-10
    sol = clarabel.DefaultSolver(sp.csc_matrix((nx, nx)), q, sp.vstack(As).tocsc(), np.concatenate(bs), cones, st).solve()
    return sol.obj_val, sol.x[-1], str(sol.status)
for T in [1e1, 1e2, 1e3, 1e4, 1e5, 1e6]:
    v, tt, stt = bounded(T)
    print('trace bound T=%.0e: kappa(T) = %+.4e   (t = %.2e, %s)' % (T, v, tt, stt), flush=True)
