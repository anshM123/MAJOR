import math, time, random
from hexsurf import *
from scipy.optimize import brentq
tri0 = tet_cover(1,(0,)*6)
def gap0(a):
    S=Surface(tri0,[a]*6); m,E,_=margin(S); return m
ac=brentq(gap0,0.5,5,xtol=1e-14); S=Surface(tri0,[ac]*6); print("genus0 threshold a=",ac,"H_c=",repr(S.h[0]))
c=find_cocycle(2); tri=tet_cover(2,c)
def gap1(a):
    S=Surface(tri,[a]*12); m,E,_=margin(S); return m
a1=brentq(gap1,0.5,5,xtol=1e-14); S=Surface(tri,[a1]*12); print("sym genus1 threshold a=",a1,"H=",repr(S.h[0]), "2Hc=",2*2.457283307908998)
m,E,geos=margin(S); print(E, len(geos))
