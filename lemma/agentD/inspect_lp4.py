import numpy as np
from sector_lp import *
for n in [4, 5]:
    C, res = solve(n)
    _, RM, RN, m, obj = build(n)
    p = res.x
    e = RN @ p
    print('n =', n, 'min', res.fun)
    for i, c in enumerate(C):
        if p[i] * m[i] > 1e-9 or abs(e[i] * m[i]) > 1e-9:
            print('  comp(#0,#1,#2)=', c, ' total p mass %.5f' % (p[i] * m[i]), ' total e mass %.5f' % (e[i] * m[i]),
                  ' obj coeff %.3f' % (obj[i] / m[i]))
