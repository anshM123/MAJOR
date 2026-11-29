import numpy as np, sys, itertools
from rep2 import *
from thincut2 import base_cuts, Pw, I3
n = int(sys.argv[1])
R = Relax2(n)
E = lambda a, b: np.outer(np.eye(3)[a], np.eye(3)[b])
def antisym_terms(s, t, V=np.eye(3), sign=-1, side='range'):
    # K = (I (x) V) P_Lambda (I (x) V^dag) on sites s,t  as a sum of products: 1/2 (I I - sum_ab E_ab (x) V E_ba V^dag)
    prods = [(0.5, {s: I3, t: I3})] + [(-0.5, {s: E(a, b), t: V @ E(b, a) @ V.conj().T}) for a in range(3) for b in range(3)]
    terms = []
    for c, d in prods:
        mats = [d.get(u, I3) for u in range(n)]
        K = F2(mats, None); Kb = F2(mats, None, conj=True)
        Id = F2([I3]*n, None); Idb = F2([I3]*n, None, conj=True)
        if side == 'range':
            terms += [(c, K, Id), (sign * c, Kb, Idb)]
        else:
            terms += [(c, Id, K), (sign * c, Idb, Kb)]
    return terms
base = solve_lp(R).fun
thin = base_cuts(R, n, np.linspace(0, np.pi/4, 9))
r1 = solve_lp(R, extra=thin).fun
anti = []
for (s, t) in itertools.combinations(range(n), 2):
    if (s, t) != (n-2, n-1): continue   # S_n symmetric relaxation: one pair suffices
    for V in [np.eye(3), np.diag([1, 1j, -1]), np.diag([1, np.exp(0.7j), np.exp(1.9j)])]:
        for sign in (-1, 1):
            anti.append(q_loc_row(R, antisym_terms(s, t, V, sign)))
r2 = solve_lp(R, extra=anti).fun
r3 = solve_lp(R, extra=thin + anti).fun
print('n=%d base %.6f | thin %.6f | antisym-pair %.6f | both %.6f' % (n, base, r1, r2, r3))
