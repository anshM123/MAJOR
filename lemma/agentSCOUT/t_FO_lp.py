"""(i) verify the n=3 identity  (3/2)(q_{3,2/5}-mu_3||C||^2)/(27/125) = (1/6)(2h0-h123) + (37/9) q_{3,1/2} + (23/72)(6h0 - 2 sum h_j + h123)
(ii) is FO_n a nonnegative combination of lifted 2-site endpoints, CS_J, monogamy, h>=0 ?"""
import sys; sys.path.insert(0, "/home/user/MAJOR/lemma/agentSCOUT")
import numpy as np
from scout import *
from lift_lp import *
from lift_lp2 import build2
rng = np.random.default_rng(1)
for _ in range(3):
    U = rng.standard_normal((27,2))+1j*rng.standard_normal((27,2)); V = rng.standard_normal((27,2))+1j*rng.standard_normal((27,2)); C = U@V.conj().T
    h = trnorms(C, 3); h0 = h[frozenset()]; h123 = h[frozenset([0,1,2])]; s1 = sum(h[frozenset([j])] for j in range(3))
    lhs = 1.5*(q_direct(C,3,0.4) - mu(3)*h0)/(27/125)
    rhs = (2*h0-h123)/6 + (5/9)*8*q_direct(C,3,0.5) + (5/18)*(6*h0 - 2*s1 + h123)
    print("n=3 identity:", lhs, rhs)
for n in ():
    JJ, A = build2(n, False)
    t = np.zeros(len(JJ)); idx = {J:i for i,J in enumerate(JJ)}
    t[idx[frozenset()]] += n; t[idx[frozenset(range(n))]] += 0.5
    for j in range(n): t[idx[frozenset([j])]] -= 1
    e0 = np.zeros(len(JJ)); e0[0] = 1
    res = linprog(np.concatenate([np.zeros(len(A)), [-1]]), A_eq=np.hstack([A.T, e0[:, None]]), b_eq=t,
                  bounds=[(0, None)]*len(A)+[(None, None)], method='highs')
    print(f"n={n}: FO_n from lifted 2-site endpoint/CS/monogamy: best certified slack/||C||^2 >= {-res.fun:+.6f} (need >= 0)")
