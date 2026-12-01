"""Dense check (m = 2, 3) of the factorised sign-flip family: L1 normal to the cone tangent, and F(t) = t^2Q2+t^3Q3+t^4Q4
with the closed forms of obstruction.closed_form."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(1, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'agentTUBE'))
import numpy as np
import tube_core as tc
from fam_F import ops
from check_fam import dense
from obstruction import closed_form
for m in (2, 3):
    for eps in (0.33, 0.8):
        C0, L1, L2, psi, phi = ops(eps, 0)
        L1d = dense(L1, m); C0d = dense(C0, m); L2d = dense(L2, m)
        T = tc.tangent_basis(m + 1)
        nt = max(abs(np.vdot(M, L1d).real) for M in T)
        Q2, Q3, N2, W2 = closed_form(eps * eps, m)
        errs = []
        for t in (0.2, -0.5):
            C = C0d + t * L1d + t * t * L2d
            F = (tc.q(C, m + 1) - tc.mu(m + 1) * np.vdot(C, C).real) / tc.mu(m + 1)
            Q4 = (F - t * t * Q2 - t ** 3 * Q3) / t ** 4
            errs.append(Q4)
        print(f"m={m} eps={eps}: max|Re<T,L1>|={nt:.1e}, |L1|^2={np.vdot(L1d,L1d).real:.6f} vs closed {N2:.6f}, "
              f"Q4 consistency {errs[0]:.6f} vs {errs[1]:.6f}, rank={np.linalg.matrix_rank(C,1e-9)}")
