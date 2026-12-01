import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(1, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'agentTUBE'))
import numpy as np
from fam_site2 import *
import tube_core as tc

def dense(op, m):
    n = m + 1
    out = 0
    for (c, M, X) in op.terms:
        T = M
        for _ in range(m):
            T = np.kron(T, X)
        out = out + c * T
    return out

rng = np.random.default_rng(0)
for m in (1, 2, 3):
    n = m + 1
    x = rng.standard_normal(NX) * 0.6
    par = unpack(x, m)
    C0, L1, L2 = build(par, m)
    Q2, Q3, Q4 = Qs(par, m)
    for t in (0.3, -0.7):
        C = dense(C0 + L1.scale(t) + L2.scale(t * t), m)
        F = (tc.q(C, n) - tc.mu(n) * np.vdot(C, C).real) / tc.mu(n)
        print(m, t, F, t**2*Q2 + t**3*Q3 + t**4*Q4, np.linalg.matrix_rank(C, 1e-9))
    # normality check vs tangent basis
    L1d = dense(L1, m)
    T = tc.tangent_basis(n)
    print(' max |Re<T,L1>| =', max(abs(np.vdot(M, L1d).real) for M in T))
