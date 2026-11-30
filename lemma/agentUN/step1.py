# Abstract inductive step Lambda(G') = G' (x) (I - sF) - (1-s) I (x) F  on the swap algebra.
# m=1: G' = alpha I + beta F; N-unit ball; evaluate N(Lambda(G')) at the vertices.
import numpy as np, itertools
from unlib import apply_swapfun, prodnorm
d=3
def N(lam,n,starts=12): return prodnorm(lambda z,n,d: apply_swapfun(lam,z,n,d),n,d,starts=starts)
def Lam(lamp,m,s):
    out={}
    for J,c in lamp.items():
        out[J]=out.get(J,0)+c; Jn=frozenset(J|{m}); out[Jn]=out.get(Jn,0)-s*c
    out[frozenset({m})]=out.get(frozenset({m}),0)-(1-s)
    return out
E=frozenset(); F=frozenset({0})
print('m=1 unit ball check, N(aI+bF):')
for a,b in [(1,0),(0,1),(1,-1),(.5,.5),(1,1),(1,-2),(-.5,1),(.7,.7)]: print(' ',a,b,round(N({E:a,F:b},1),6))
for s in [.5,2/3]:
    for a,b in [(1,0),(-1,0),(0,1),(0,-1),(1,-1),(-1,1)]:
        print('s=%.3f vertex (%g,%g): N(Lambda)=%.6f'%(s,a,b,N(Lam({E:a,F:b},1,s),2)))
print('refined class: hexagon and spec(Theta) in [-2,1]  (Theta = alpha I + 3 beta Omega)')
for s in [.5,2/3]:
    for a,b in [(1,0),(1,-1),(-.5,-.5),(-1,0),(-1,2/3)]:
        print('s=%.3f vertex (%g,%.3f): N(Lambda)=%.6f'%(s,a,b,N(Lam({E:a,F:b},1,s),2)))
