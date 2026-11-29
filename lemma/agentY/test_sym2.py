import numpy as np, time
from ycore import *; from anchors import *; from symsdp import *
S = Setup(2)
for name, a in [('ghz', ghz(2)), ('(10,10,1)', ghz(2, (10, 10, 1))), ('w', wstate(2))]:
    sf = SymFO(S, a.real)
    print(name, sf.info())
    print(' raw', np.round(sf.margins(sf.B0), 5))
    t, Y = sf.solve(verbose=False)
    print(' t3 >= %.6f margins %s nfev %d' % (t, np.round(sf.margins(Y), 6), sf.nfev), flush=True)
