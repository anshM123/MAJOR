"""Which families of degree-6 blocks exclude D's n = 4 witness (degree-4 moments pinned)?"""
from rep3 import Relax
from witness_clar import witness_pins, margin
R = Relax(4)
pins, Qw = witness_pins(R)
fams = [
    ('zzzb all', lambda bl: bl[0] == 'zzzb'),
    ('zzz all', lambda bl: bl[0] == 'zzz'),
    ('zzzb, blocks with a j=0 factor', lambda bl: bl[0] == 'zzzb' and 0 in bl[1]),
    ('zzzb, no j=0 factor', lambda bl: bl[0] == 'zzzb' and 0 not in bl[1]),
    ('zzzb, no j=3 factor', lambda bl: bl[0] == 'zzzb' and 3 not in bl[1]),
    ('zzzb, lambda in {0,1}^4', lambda bl: bl[0] == 'zzzb' and set(bl[1]) <= {0, 1}),
    ('zzzb, lambda in {0,1,2}^4', lambda bl: bl[0] == 'zzzb' and set(bl[1]) <= {0, 1, 2}),
    ('zzzb, lambda in {1,2,3}^4', lambda bl: bl[0] == 'zzzb' and set(bl[1]) <= {1, 2, 3}),
    ('zzzb, lambda in {1,2}^4', lambda bl: bl[0] == 'zzzb' and set(bl[1]) <= {1, 2}),
    ('zzzb, (1,1,1,1) only', lambda bl: bl[0] == 'zzzb' and bl[1] == (1, 1, 1, 1)),
    ('zzzb, sizes <= 9', lambda bl: bl[0] == 'zzzb' and bl[2] <= 9),
]
for name, keep in fams:
    print('%-36s margin %s' % (name, margin(R, keep, pins)), flush=True)
