"""Exact TB_M for GHZ-type rank-one C = g g^dag, g = (|0..0>+...+|d'-1..d'-1>)/sqrt(d'), d' in {2,3}: t_J = 1/d' for 0<|J|<n."""
import sys
from fractions import Fraction as Fr
from math import comb
def law(n, dp):
    S = [Fr(1)] + [Fr(comb(n, k), 3**k)/dp for k in range(1, n)] + [Fr(1, 3**n)]
    return [sum((-1)**(j-k)*comb(j, k)*S[j] for j in range(k, n+1)) for k in range(n+1)]
sig = Fr(sys.argv[1]); M = int(sys.argv[2])
for dp in (2, 3):
    for n in list(range(2, 13)) + [16, 20, 30, 40]:
        P = law(n, dp); tb = sum((-sig)**k*P[k] for k in range(M+1)); r = sum((-sig)**k*P[k] for k in range(n+1))
        print("d'=%d n=%2d TB_%d=%+.6f  r=%+.6f  P0..3=%s" % (dp, n, M, float(tb), float(r), [round(float(x), 4) for x in P[:4]]))
