import sys; sys.path.insert(0,'.')
from olib import *
rng=np.random.default_rng(0)
for d in [2,3]:
    n=3; e=[float(x) for x in eta(n,d)]
    O=Op(n,d)
    s=np.array([0,0,-2,3.])*e[1]/1.0 if d==2 else None
    if d==3: # conj M gauge scaled by c: g(1,0)=c,g(0,1)=3c,g(1,1)=-2c; but eta differs: check
        pass
    if d==2:
        g=gfun(n,eta(n,d),s); print(g)
        best=min(O.seesaw(g,rng)[0] for _ in range(20)); print('d',d,'min',best)
