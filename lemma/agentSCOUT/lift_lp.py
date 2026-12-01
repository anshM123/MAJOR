"""Coarse-graining LP at s = 2/5.  Coordinates: h_J = ||Tr_J C||^2, J subset [n].
Lifted inequalities: a valid K-site inequality nu(h^K) >= 0 applied to the rank-<=2 operators obtained from C by,
at each site outside K, either tracing it (Omega) or contracting it with <a|.|b> summed over a,b (identity).
In h-coordinates: site j not in K with 'trace' puts j into J; with 'identity' leaves it out.
So lift(nu, K, Tr-set R) has coefficient nu_{J'} on h_{J' u R} (J' subset K, R subset K^c).
Base inequalities: |K|=0: h >= 0;  |K|=1: rank-2 CS  h_0 - h_1/2 >= 0;  |K|=2: endpoint q_{2,1/2} >= 0 (BGH);
optional |K|=3: endpoint q_{3,1/2} >= 0 (three-copy theorem, disputed).
Question: is the n-site target (q_{2/5} >= 0, or sharp q_{2/5} >= mu_n ||C||^2) a nonnegative combination?"""
import itertools, numpy as np, sys
from scipy.optimize import linprog
def subsets(S):
    S = list(S); return [frozenset(c) for k in range(len(S)+1) for c in itertools.combinations(S, k)]
def endpoint(m, s):
    """coefficients on h_J (J subset range(m)) of q_{m,s}"""
    return {J: (-s)**len(J) for J in subsets(range(m))}
def build(n, use3=False, extra=()):
    JJ = subsets(range(n)); idx = {J: i for i, J in enumerate(JJ)}
    base = {0: [ {frozenset(): 1.0} ], 1: [ {frozenset(): 1.0, frozenset([0]): -0.5} ], 2: [endpoint(2, 0.5)]}
    if use3: base[3] = [endpoint(3, 0.5)]
    rows = []; labels = []
    for k, nus in base.items():
        if k > n: continue
        for K in itertools.combinations(range(n), k):
            rest = [j for j in range(n) if j not in K]
            for nu in nus:
                for R in subsets(rest):
                    v = np.zeros(len(JJ))
                    for Jp, c in nu.items():
                        Jfull = frozenset(K[i] for i in Jp) | R
                        v[idx[Jfull]] += c
                    rows.append(v); labels.append((k, K, tuple(sorted(R))))
    return JJ, np.array(rows), labels
def target(n, s, sharp):
    JJ = subsets(range(n)); t = np.array([(-s)**len(J) for J in JJ])
    if sharp: t[0] -= (1-s)**(n-1)*(1-2*s)
    return t
if __name__ == "__main__":
    s = 0.4
    for use3 in (False, True):
        for n in (2, 3, 4, 5, 6):
            if use3 and n < 3: continue
            JJ, A, lab = build(n, use3)
            for sharp in (False, True):
                t = target(n, s, sharp)
                # maximise eps such that t - eps*h_empty-ish margin ... simple feasibility: t = A^T alpha, alpha>=0
                res = linprog(np.zeros(len(A)), A_eq=A.T, b_eq=t, bounds=(0, None), method='highs')
                # also: best margin: largest gamma with q_s - gamma*h_0 in cone
                e0 = np.zeros(len(JJ)); e0[0] = 1
                res2 = linprog(np.concatenate([np.zeros(len(A)), [-1]]), A_eq=np.hstack([A.T, e0[:, None]]),
                               b_eq=target(n, s, False), bounds=[(0, None)]*len(A)+[(None, None)], method='highs')
                gam = -res2.fun if res2.status == 0 else None
                print(f"use3={use3} n={n} {'sharp' if sharp else 'q>=0 '}: feasible={res.status==0}   best certified q/||C||^2 >= {gam:.6f}  (mu_n={0.6**n/3:.6f})")
