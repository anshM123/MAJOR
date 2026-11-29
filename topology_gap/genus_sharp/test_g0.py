import math, time
import mpmath as mp
from hexsurf import *

def sigma(H):
    a = 2*mp.cosh(mp.mpf(H)/2)
    f = lambda x: x**3-3*x**2-6*a**2*x-(a**4+4*a**2-4)
    lo, hi = mp.mpf(0), mp.mpf(10)
    while f(hi) < 0: hi *= 2
    for _ in range(200):
        mid=(lo+hi)/2
        if f(mid)<0: lo=mid
        else: hi=mid
    return float(2*mp.acosh(lo/2))

tri = tet_cover(1, (0,)*6)
for a in [0.3, 0.6, 1.0]:
    S = Surface(tri, [a]*6)
    t0=time.time()
    E, geos = entropy_vector(S, 2*S.h[0]+0.5)
    print("a",a,"h",S.h, "E",[round(x,10) for x in E], "sigma(h)",sigma(S.h[0]), "ngeo",len(geos), "time",round(time.time()-t0,2))
# random asymmetric: compare pair systole to Palesi unequal bound (should be <=)
import random
random.seed(1)
for k in range(3):
    a=[random.uniform(0.2,1.5) for _ in range(6)]
    S=Surface(tri,a)
    E,geos=entropy_vector(S, 2*max(S.h)+1)
    print("h",S.h.round(4),"E",[round(x,6) for x in E])
