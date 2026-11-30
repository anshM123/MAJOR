"""Exact (rational) check of the rank-one law-level LP solution: repair float solution by mixing with delta_empty, verify."""
import sys, numpy as np, r1lp
from fractions import Fraction as Fr
from math import comb
def polyfr(n, m):
    # coefficients of (2+z)^{n-m}(4-z)^m / 3^n, exact
    a = [Fr(0)]*(n+1)
    for i in range(n-m+1):
        for l in range(m+1):
            a[i+l] += comb(n-m, i)*2**(n-m-i)*comb(m, l)*4**(m-l)*(-1)**l
    return [x/3**n for x in a]
n = int(sys.argv[1]); sig = Fr(sys.argv[2]); M = 2
v, x = r1lp.solve(n, float(sig), M)
L = [polyfr(n, m) for m in range(n+1)]
def evalw(w):
    law = [sum(w[m]*L[m][k] for m in range(n+1)) for k in range(n+1)]
    mu = [sum(w[m]*Fr(r1lp.kraw(n, j, m), comb(n, j)) for m in range(n+1)) for j in range(n+1)]
    tb = sum((-sig)**k*law[k] for k in range(M+1))
    return law, mu, tb
w = [Fr(max(xi, 0)).limit_denominator(10**12) for xi in x]; s = sum(w); w = [wi/s for wi in w]
law, mu, tb = evalw(w)
print("n=%d float LP=%.3e  rational: TB=%.6e  min P_k=%.3e  min mu=%.3e" % (n, v, float(tb), float(min(law)), float(min(mu))))
# repair: w_eps = (1-e) w + e delta_0 ; find smallest e making all constraints >= 0
lawd, mud, tbd = evalw([Fr(1)]+[Fr(0)]*n)
e = Fr(0)
for a, b in list(zip(law, lawd))+list(zip(mu, mud)):
    if a < 0: e = max(e, (-a)/(b-a))
we = [(1-e)*wi for wi in w]; we[0] += e
law, mu, tb = evalw(we)
print("  repaired e=%.3e : TB=%.6e  min P_k=%s  min mu=%s" % (float(e), float(tb), float(min(law)), float(min(mu))))
