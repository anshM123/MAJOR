# two-replica LP + ONE-SIDED thin-copy localizers  E[q_n(P_w C)] >= 0  (range thin at one copy; co-range free)
import numpy as np, sys, itertools
from rep2 import *
from thincut2 import base_cuts, Pw, I3, terms_of
n = int(sys.argv[1])
R = Relax2(n)
thetas = np.linspace(0, np.pi/4, 9)
two = base_cuts(R, n, thetas)
one = []
for th in thetas:
    for nthin in range(1, n+1):
        mats = [I3]*(n-nthin) + [Pw(th)]*nthin
        K = F2(mats, None); Kb = F2(mats, None, conj=True); Id = F2([I3]*n, None); Idb = F2([I3]*n, None, conj=True)
        for sign in (-1, 1):
            one.append(q_loc_row(R, [(1.0, K, Id), (float(sign), Kb, Idb)]))
            # range thin at the last copy via P_w, co-range thin via P_w' with a different plane
            for th2 in thetas[::2]:
                mats2 = [I3]*(n-1) + [Pw(th2) @ np.diag([1, 1, 1j]) if False else Pw(th2 + 0.3)]
                L = F2(mats2, None); Lb = F2(mats2, None, conj=True)
                one.append(q_loc_row(R, [(1.0, K, L), (float(sign), Kb, Lb)]))
print('n=%d base %.6f | two-sided thin %.6f | one-sided thin %.6f | all %.6f' % (
    n, solve_lp(R).fun, solve_lp(R, extra=two).fun, solve_lp(R, extra=one).fun, solve_lp(R, extra=two+one).fun))
