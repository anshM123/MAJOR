"""n=1 necessary condition G(|01>) >= 0 for SUMS C = sum lam_t L_t (x) M_t (extreme covariant generators),
unflagged (common z) -- an LMI in lam. Bisection in alpha."""
import numpy as np, cvxpy as cp, sys
from omega1 import Cn
from sdp_sum import gens, rho_coef
def Gmat(d, p, z):
    u = np.eye(d).reshape(-1)
    return np.block([[Cn(np.outer(u, u), d, 1, *p), Cn(np.outer(z, u), d, 1, *p)],
                     [Cn(np.outer(u, z), d, 1, *p), Cn(np.outer(z, z), d, 1, *p)]])
def feas(d, alpha, zs):
    G = gens(d); lam = cp.Variable(4, nonneg=True); t = cp.Variable()
    cons = [sum(lam[i]*rho_coef(d, *G[i])[0] for i in range(4)) == 1,
            sum(lam[i]*rho_coef(d, *G[i])[1] for i in range(4)) == alpha, t <= 1]
    for z in zs:
        M = sum(lam[i]*Gmat(d, G[i], z) for i in range(4)); M = (M+M.T)/2
        cons.append(M >> t*np.eye(2*d*d))
    pr = cp.Problem(cp.Maximize(t), cons); pr.solve(solver='CLARABEL')
    return t.value, lam.value
if __name__ == '__main__':
    d = int(sys.argv[1]); z = np.zeros(d*d); z[1] = 1
    lo, hi = -1/d + 0.05, -0.9
    for it in range(30):
        mid = (lo+hi)/2; tv, lam = feas(d, mid, [z])
        if tv is not None and tv >= -1e-9: lo = mid
        else: hi = mid
    print("d=%d unflagged-sum n=1 G(|01>) threshold alpha=%.6f lam=%s" % (d, lo, np.round(feas(d, lo, [z])[1], 5)))
