"""usage: python3 run4.py n [btypes comma] ; solves Q^-, Q^+ (iso) and Q^+ (no iso) with 4 replicas."""
import sys, time, numpy as np
from rep4 import Relax4, solve
n = int(sys.argv[1])
bt = tuple(sys.argv[2].split(',')) if len(sys.argv) > 2 else ('zzzz', 'zzzb', 'zzbb')
R = Relax4(n, btypes=bt)
for name, obj, iso in [('Q^- iso', R.objm, True), ('Q^+ iso', R.objp, True), ('Q^+ all z', R.objp, False),
                       ('Q^- all z', R.objm, False)]:
    t0 = time.time()
    sol, kept = solve(R, obj, iso=iso)
    print('n=%d 4-rep %s blocks=%s: %s primal %+.6e dual %+.6e (%.0fs)' % (n, name, ','.join(bt), sol.status,
          sol.obj_val, sol.obj_val_dual, time.time() - t0), flush=True)
