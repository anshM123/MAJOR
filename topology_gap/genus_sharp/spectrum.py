import numpy as np, collections
from hexsurf import *
tri = tet_cover(2, find_cocycle(2))
a = [1.781152730982929, 2.239160185422091, 2.2817049183169438, 1.7811527309829263, 1.781152730982911, 2.281704918316921, 2.2391601854220395, 1.7811527309829627, 2.3420248749600057, 2.2419132567587763, 1.7811527309829682, 1.7811527309829605]
S = Surface(tri, a); H = S.h.mean()
geos = enumerate_fast(S, 2*H+0.01)
curves = distinct_curves(S, geos)
b = S.bclass
def ctype(c):
    for i in range(4):
        if c == b[i]: return 'sing%d' % (i+1)
    for (i,j) in [(0,1),(0,2),(0,3)]:
        if c == b[i]^b[j]: return 'pair%d%d' % (i+1, j+1)
    if c == 0: return 'null'
    return 'nonsep'
cnt = collections.Counter((round(c['len'], 6), ctype(c['cls'])) for c in curves)
for (l, t), k in sorted(cnt.items()): print("%.6f %-7s x%d" % (l, t, k))
print("H=", H)
