"""Sum-of-products version: C = sum_{s,r} lam_{sr} L_s (x) M_r, covariant extreme maps
 L_+ = Tr I + T, L_- = Tr I - T  (Choi I +- F);  M_1 = id (Choi uu^T), M_2 = d Tr I - id (Choi dI - uu^T).
Every sum of products of covariant CP maps has this form with lam >= 0 (simplicial cones).
Jointly convex SDP in (lam, q).  Normalise C(uu^T) = I + alpha F."""
import numpy as np, cvxpy as cp, sys, warnings
warnings.filterwarnings('ignore')
from sdp import Problem, INV
GEN = {('+', 1): (1, 1, 0, 1), ('-', 1): (1, -1, 0, 1), ('+', 2): None, ('-', 2): None}
def gens(d):
    return [(1, 1, 0, 1), (1, -1, 0, 1), (1, 1, d, -1), (1, -1, d, -1)]  # (a,b,c,e)
def rho_coef(d, a, b, c, e):
    return (a*c*d + a*e + b*c, b*e)  # coefficient of I, F
def solve(P, alpha, solver='SCS', ret=False):
    d = P.d; G = gens(d)
    lam = cp.Variable(4, nonneg=True); t = cp.Variable()
    q = cp.Variable(24)
    cI = sum(lam[i]*rho_coef(d, *G[i])[0] for i in range(4)); cF = sum(lam[i]*rho_coef(d, *G[i])[1] for i in range(4))
    cons = [cI == 1, cF == alpha]
    cons += [q[k] == q[INV[k]] for k in range(24) if INV[k] > k]
    Jeq = sum(lam[i]*P.Jeq(*G[i]) for i in range(4))
    cons.append(P.Eq @ q == Jeq)
    Jbl = [P.Jblocks(*g) for g in G]
    for bi, Bb in enumerate(P.B1):
        n = Bb.shape[1]
        Jb = sum(lam[i]*Jbl[i][bi] for i in range(4))
        Qb = sum(q[k]*Bb[k] for k in range(24))
        S1 = Jb + Qb; S2 = Jb - Qb
        cons += [(S1+S1.T)/2 >> t*np.eye(n), (S2+S2.T)/2 >> 0]
    for Bb in P.B2:
        n = Bb.shape[1]; Qb = sum(q[k]*Bb[k] for k in range(24))
        cons += [(Qb+Qb.T)/2 >> t*np.eye(n)]
    cons.append(t <= 1)
    pr = cp.Problem(cp.Maximize(t), cons); pr.solve(solver=solver)
    if ret: return t.value, lam.value, q.value, pr.status
    return t.value, lam.value, pr.status
if __name__ == '__main__':
    d = int(sys.argv[1]); P = Problem(d)
    for al in [float(x) for x in sys.argv[2].split(',')]:
        t, lam, st = solve(P, al)
        print("d=%d alpha=%.4f t=%s lam=%s %s" % (d, al, t, None if lam is None else np.round(lam, 5), st), flush=True)
