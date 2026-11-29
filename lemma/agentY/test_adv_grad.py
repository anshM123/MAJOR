import numpy as np
from ycore import *; from anchors import *; from symsdp import *; from advsym import *
S = Setup(2)
basis = np.stack([word('00').real, word('11').real, word('22').real], 1)
th = np.array([1.0, 0.7, 0.3])
a = basis @ th
perms, charges = stabiliser(a.astype(complex), 2)
af = AdvFO(S, a, perms, charges)
rng = np.random.default_rng(0)
Y = [y + 0.01*(lambda R: R + R.T)(rng.normal(size=y.shape)) for y in af.B0]
f, GY, lmin, ga = af.fg_full(Y, 50.0)
a = af.a
for trial in range(3):
    dth = rng.normal(size=3); da = basis @ dth
    h = 1e-6
    af.set_anchor(a + h*da); fp = af.fg_full(Y, 50.0)[0]
    af.set_anchor(a - h*da); fm = af.fg_full(Y, 50.0)[0]
    # f depends on a/|a|; ga is gradient wrt unit a; directional derivative of normalised
    u = a/np.linalg.norm(a); du = (da - (da@u)*u)/np.linalg.norm(a)
    print('FD %.6e  analytic %.6e' % ((fp-fm)/(2*h), ga @ du))
