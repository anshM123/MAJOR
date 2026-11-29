"""Three-replica relaxation of the PAIR statement on isotropic z: min Q^+ = (S_A + S_B)/2 and min Q^- = Q.
usage: python3 pair_rep3.py n"""
import numpy as np, sys, itertools
from rep3 import Relax, MIDX, ID
from rep3_clar import solve_clarabel
n = int(sys.argv[1])
R = Relax(n)
A_in = MIDX[((0, 4), (1, 3), (2, 5))]; B_in = MIDX[((0, 1), (2, 5), (3, 4))]
objp = np.zeros(R.norb)
for r in range(n + 1):
    for K in itertools.combinations(range(n), r):
        cf = (-0.5) ** (n - r) / 2
        objp[R.orbit_of([A_in if s in K else ID for s in range(n)])] += cf
        objp[R.orbit_of([B_in if s in K else ID for s in range(n)])] += cf
for name, ob in [('Q^+ (real projector endpoint)', objp), ('Q^- = Q', R.obj)]:
    sol, kept = solve_clarabel(R, lambda bl: True, obj=ob)
    print('n=%d three-replica min %s = %+.4e (%s)' % (n, name, sol.obj_val, sol.status), flush=True)
