import sys; sys.path.insert(0,'.')
from olib import *
from cutlp import randvec, randprod
rng=np.random.default_rng(1)
n,d=3,2; O=Op(n,d); et=eta(n,d)
for s in [np.array([-200,-200,-200,200.]), np.array([0,0,-2,3.])*70/9]:
    g=gfun(n,et,s)
    vals=[]
    for i in range(300):
        phi=randvec(O,rng) if i%3 else randprod(O,rng)
        if i%3==2: phi=randprod(O,rng)+0.05*randvec(O,rng); phi/=np.linalg.norm(phi)
        vals.append(np.linalg.eigvalsh(O.M(phi,g))[0])
    # mixed
    for i in range(100):
        A=rng.standard_normal((O.D,3))+1j*rng.standard_normal((O.D,3)); rho=A@A.conj().T; rho/=np.trace(rho).real
        vals.append(np.linalg.eigvalsh(O.M(rho,g))[0])
    print(s, min(vals))
