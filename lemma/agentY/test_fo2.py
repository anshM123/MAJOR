import numpy as np, time
from ycore import *; from anchors import *; from fosdp import *
S = Setup(2); rng = np.random.default_rng(5)
for name, a, real in [('ghz', ghz(2), True), ('w', wstate(2), True), ('(10,10,1)', ghz(2, (10, 10, 1)), True), ('haar0', haar(9, rng), False), ('haar1', haar(9, rng), False)]:
    fo = FO(S, a, real=real)
    print(name, 'raw margins', np.round(fo.margins(fo.Y0()), 5))
    t, Y = fo.solve(verbose=False)
    print(name, 't3 >= %.6f' % t, 'margins', np.round(fo.margins(Y), 6), 'nfev', fo.nfev, flush=True)
