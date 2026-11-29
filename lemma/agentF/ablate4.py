"""Ablations of the n = 4 three-replica SDP (charge-1 block z z zbar unless stated)."""
import sys
from rep3 import Relax
from rep3_clar import solve_clarabel
n = int(sys.argv[1]) if len(sys.argv) > 1 else 4
R = Relax(n)
tests = [
    ('zzzb, all lambda', lambda bl: bl[0] == 'zzzb'),
    ('zzzb, no j=0 (pseudoscalar) factor', lambda bl: bl[0] == 'zzzb' and 0 not in bl[1]),
    ('zzzb, no j=3 factor', lambda bl: bl[0] == 'zzzb' and 3 not in bl[1]),
    ('zzzb, no j=2 factor', lambda bl: bl[0] == 'zzzb' and 2 not in bl[1]),
    ('zzzb, no j=1 factor', lambda bl: bl[0] == 'zzzb' and 1 not in bl[1]),
    ('zzzb, lambda in {1,2}^n only', lambda bl: bl[0] == 'zzzb' and set(bl[1]) <= {1, 2}),
    ('zzzb, at most 2 sites with j=1', lambda bl: bl[0] == 'zzzb' and bl[1].count(1) <= 2),
    ('zzzb, at most 3 sites with j=1', lambda bl: bl[0] == 'zzzb' and bl[1].count(1) <= 3),
    ('zzzb, blocks of size <= 12', lambda bl: bl[0] == 'zzzb' and bl[2] <= 12),
    ('zzzb, blocks of size <= 24', lambda bl: bl[0] == 'zzzb' and bl[2] <= 24),
]
for name, keep in tests:
    sol, kept = solve_clarabel(R, keep)
    print('%-40s %3d blocks  min Q = %+.4e  (%s)' % (name, len(kept), sol.obj_val, sol.status), flush=True)
