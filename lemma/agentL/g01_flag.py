"""n=1 necessary condition for the FLAGGED dilation, single-flag z = |tt>(x)|01>:
 for each flag t: [[rho(lam), lam_t X_t],[lam_t X_t^T, lam_t Z_t]] >= 0, X_t=C_t(|01><u|), Z_t=C_t(|01><01|).
Flags: a grid of covariant products (a=c=1) plus the 4 extreme generators. LMI in lam; bisection in alpha."""
import numpy as np, cvxpy as cp, sys
from omega1 import Cn
from sdp_sum import rho_coef
def mats(d, p):
    u = np.eye(d).reshape(-1); z = np.zeros(d*d); z[1] = 1
    return (Cn(np.outer(u, u), d, 1, *p), Cn(np.outer(z, u), d, 1, *p), Cn(np.outer(z, z), d, 1, *p))
def flags(d, nb=9, ne=9):
    G = [(1, 1, 0, 1), (1, -1, 0, 1), (1, 1, d, -1), (1, -1, d, -1)]
    for b in np.linspace(-0.95, -0.05, nb):
        for e in np.geomspace(0.2, 8, ne):
            G.append((1, b, 1, e))
    return G
def feas(d, alpha, G, single_only=True):
    T = len(G); Ms = [mats(d, g) for g in G]
    lam = cp.Variable(T, nonneg=True); t = cp.Variable()
    cons = [sum(lam[i]*rho_coef(d, *G[i])[0] for i in range(T)) == 1,
            sum(lam[i]*rho_coef(d, *G[i])[1] for i in range(T)) == alpha, t <= 1]
    rho = sum(lam[i]*Ms[i][0] for i in range(T)); n = d*d
    for i in range(T):
        M = cp.bmat([[rho, lam[i]*Ms[i][1]], [lam[i]*Ms[i][1].T, lam[i]*Ms[i][2]]])
        cons.append((M+M.T)/2 >> t*np.eye(2*n) * 0)  # pure feasibility (degenerate flags allowed)
    # common-z (all flags, c_t = 1) condition too
    X = sum(lam[i]*Ms[i][1] for i in range(T)); Z = sum(lam[i]*Ms[i][2] for i in range(T))
    M = cp.bmat([[rho, X], [X.T, Z]]); cons.append((M+M.T)/2 >> 0)
    pr = cp.Problem(cp.Minimize(0), cons)
    try: pr.solve(solver='SCS', eps=1e-7)
    except Exception: return 'fail', None
    return pr.status, lam.value
if __name__ == '__main__':
    d = int(sys.argv[1]); G = flags(d)
    lo, hi = -0.15, -0.6
    for it in range(25):
        mid = (lo+hi)/2; st, lam = feas(d, mid, G)
        if st in ('optimal','optimal_inaccurate'): lo = mid
        else: hi = mid
    st, lam = feas(d, lo, G)
    sup = [(G[i], round(lam[i], 5)) for i in range(len(G)) if lam[i] > 1e-6]
    print("d=%d flagged single-flag z=|01> necessary threshold alpha=%.6f support=%s" % (d, lo, sup))
