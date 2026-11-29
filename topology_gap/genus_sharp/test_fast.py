import time, numpy as np
from hexsurf import *
tri=tet_cover(2,find_cocycle(2))
a=[1.781153,2.239160,2.281705,1.781153,1.781153,2.281705,2.239160,1.781153,2.342025,2.241913,1.781153,1.781153]
S=Surface(tri,a)
t=time.time(); m1,E1,g=margin(S); t1=time.time()-t
t=time.time(); m2,E2=margin_fast(S); t2=time.time()-t
print(S.h, m1, m2, t1, t2); print(E1); print(E2)
r=enumerate_fast(S, 2*S.h.mean()+0.5)
print(len(g), len(r), sorted(x[0] for x in g)[:5], sorted(x[0] for x in r)[:5])
