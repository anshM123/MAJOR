"""Flagged (product-form) certificate for a sum of covariant products.
C = sum_t L_t (x) M_t is realised as ONE product Lt(x)Mt on a middle space C^T (x) C^d with flags:
  Lt(|t><s| (x) X) = delta_ts L_t(X),  Mt(|t><s| (x) Y) = delta_ts M_t(Y),  ut = sum_t |t,t> (x) u.
Then (Lt(x)Mt)(ut ut^*) = sum_t C_t(uu^*) = rho exactly, and Faisal's Lemmas 4-6 apply verbatim (product form).
After the diagonal flag-phase twirl (D (x) Dbar on the input flags), Qt has
  - flag sectors |t t'> (t != t'): can be taken 0 (J there is PSD, all conditions trivially hold);
  - flag-diagonal sector span{|t t>}: a T x T block matrix Qh[t][s] of walled-Brauer elements.
Conditions:  diag(J_t) +- Qh >= 0;  (Qh^Gamma)[s][t] = Qh[t][s]^Gamma  >= 0;  J_t(u x o) = sum_s Qh[t][s](u x o).
J_t = lam_t * J(gen_t);  lam >= 0;  sum_t lam_t C_t(uu) = I + alpha F."""
import numpy as np, cvxpy as cp, sys, warnings
warnings.filterwarnings('ignore')
from sdp import Problem, INV
from sdp_sum import rho_coef

def solve(P, alpha, G, solver='SCS', ret=False, verbose=False, pure=False):
    d = P.d; T = len(G)
    lam = cp.Variable(T, nonneg=True); t = cp.Variable()
    V = {}
    for a in range(T):
        for b in range(a, T):
            V[a, b] = cp.Variable(24)
    def coef(a, b):  # coefficient vector of Qh[a][b]
        if a <= b: return V[a, b]
        return cp.hstack([V[b, a][INV[k]] for k in range(24)])  # transpose
    cons = [cp.sum([lam[i]*rho_coef(d, *G[i])[0] for i in range(T)]) == 1,
            cp.sum([lam[i]*rho_coef(d, *G[i])[1] for i in range(T)]) == alpha]
    for a in range(T):
        cons += [V[a, a][k] == V[a, a][INV[k]] for k in range(24) if INV[k] > k]
    # anchoring
    Jeqs = [P.Jeq(*g) for g in G]
    for a in range(T):
        cons.append(lam[a]*Jeqs[a] == sum(P.Eq @ coef(a, b) for b in range(T)))
    Jbl = [P.Jblocks(*g) for g in G]
    for bi, Bb in enumerate(P.B1):
        n = Bb.shape[1]
        Qb = [[sum(coef(a, b)[k]*Bb[k] for k in range(24)) for b in range(T)] for a in range(T)]
        for sgn in (+1, -1):
            M = cp.bmat([[(lam[a]*Jbl[a][bi] if a == b else np.zeros((n, n))) + sgn*Qb[a][b] for b in range(T)] for a in range(T)])
            cons.append((M + M.T)/2 >> (t*np.eye(n*T) if (sgn > 0 and not pure) else 0))
    for Bb in P.B2:
        n = Bb.shape[1]
        Qg = [[sum(coef(a, b)[k]*Bb[k] for k in range(24)) for b in range(T)] for a in range(T)]
        M = cp.bmat([[Qg[b][a] for b in range(T)] for a in range(T)])  # (s,t) entry = Qh[t][s]^Gamma
        cons.append((M + M.T)/2 >> (t*np.eye(n*T) if not pure else 0))
    cons.append(t <= 1)
    pr = cp.Problem(cp.Maximize(t) if not pure else cp.Minimize(0), cons)
    pr.solve(solver=solver, verbose=verbose)
    if ret: return t.value, lam.value, {k: v.value for k, v in V.items()}, pr.status
    return t.value, lam.value, pr.status

def gens_ext(d):
    return [(1, 1, 0, 1), (1, -1, 0, 1), (1, 1, d, -1), (1, -1, d, -1)]

if __name__ == '__main__':
    d = int(sys.argv[1]); P = Problem(d)
    mode = sys.argv[3] if len(sys.argv) > 3 else 'ext'
    G = gens_ext(d)
    if mode == 'ext+':
        # add interior covariant products as extra flags
        for b in (-0.8, -0.6, -0.4):
            for e in (0.6, 1.2, 2.5):
                G.append((1, b, 1, e))
    for al in [float(x) for x in sys.argv[2].split(',')]:
        tv, lam, st = solve(P, al, G)
        print("d=%d T=%d alpha=%.4f t=%s lam=%s %s" % (d, len(G), al, tv, None if lam is None else np.round(lam, 4), st), flush=True)
