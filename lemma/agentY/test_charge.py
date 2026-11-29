import numpy as np, time
from ycore import *; from anchors import *; from chargefo import *
S = Setup(2)
for name, a in [('ghz', ghz(2)), ('(10,10,1)', ghz(2, (10, 10, 1)))]:
    cf = ChargeFO(S, a.real); print(name, cf.info())
    print(' raw', np.round(cf.margins(cf.B0), 5))
    t, Y = cf.solve(verbose=False, betas=(100, 300, 1000, 3000))
    print(' t3>=%.6f' % t, np.round(cf.margins(Y), 6))
S = Setup(3); a = xiong_pw().real
cf = ChargeFO(S, a); print('pw', cf.info()); print(' raw', np.round(cf.margins(cf.B0), 5))
# raw_blocks path check
B0b = cf.raw_blocks(); print(' raw_blocks diff', max(np.abs(x-y).max() for x, y in zip(B0b, cf.B0)))
