import numpy as np, time
from ycore import *; from anchors import *; from clsdp import *
S = Setup(2)
for name, s in [('ghz', (1, 1, 1)), ('schmidt(1,.5,.2)', (1, .5, .2)), ('rank2 (1,1,0)', (1, 1, 0)), ('product', (1, 0, 0)), ('(10,10,1)', (10, 10, 1))]:
    a = ghz(2, s)
    t0 = time.time()
    t, B, st = solve_real(S, a)
    print('%-18s t*=%.6f %s  check(up,lo,cp,ker)=%s  %.1fs' % (name, t, st, np.round(check_B(S, a, B), 6), time.time()-t0), flush=True)
