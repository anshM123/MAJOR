import sys
sys.dont_write_bytecode = True
sys.argv = ['x']
import numpy as np, val3, onecut, pd2
oc = onecut.OneCut(3, val3.lams, 'Qp', False)
x = val3.x; z = val3.z
y = oc.P.Nn.T @ (x - oc.P.x0)
err = 0
for li, L2 in enumerate(oc.P.L):
    G = val3.full_gram(z, L2.lam)
    for k2i, k2 in enumerate(L2.K1.kappas):
        if (li, k2i) in oc.triv:
            F0, Ax = oc.triv[(li, k2i)]
            M = F0 + pd2.unpack(Ax @ y, k2['m'])
            U1 = k2['U'][:, 0, :]
            ref = np.sqrt(k2['d']) * U1.T @ G @ U1
            err = max(err, np.abs(M - ref).max())
print('onecut branching rows vs true Gram: max err %.2e' % err)
