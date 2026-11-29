from rep3 import Relax
from witness_clar import witness_pins, margin
import itertools
R = Relax(4)
pins, Qw = witness_pins(R)
lams = sorted(set(bl[1] for bl in R.blocks if bl[0] == 'zzzb' and set(bl[1]) <= {1, 2}))
sz = {bl[1]: bl[2] for bl in R.blocks if bl[0] == 'zzzb'}
print('zzzb blocks in {1,2}^4 with reduced sizes:', [(l, sz[l]) for l in lams])
for r in range(1, len(lams) + 1):
    for S in itertools.combinations(lams, r):
        m = margin(R, lambda bl, S=S: bl[0] == 'zzzb' and bl[1] in S, pins)
        if m[0] < -1e-6:
            print('excluding subset', S, m)
