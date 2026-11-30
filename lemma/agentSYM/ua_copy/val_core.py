import numpy as np, sys, time
sys.path.insert(0,'strat_copy')
from sd2 import lam, Wb
from core import *
rng=np.random.default_rng(0)
for n in (1,2,3):
    for name,v in (("W",wstate(n) if n>1 else np.array([1.,0,0])),("rc",rng.normal(size=3**n)+1j*rng.normal(size=3**n))):
        T,A=dense_T(v,0.4)
        ev=np.linalg.eigvalsh(T)
        lo,hi,_=lam(v.astype(complex),0.4,n)
        print(n,name,"dense mine [%.6f, %.6f]  sd2 [%.6f, %.6f]  mult(1)=%d"%(ev.min(),ev.max(),lo,hi,np.sum(abs(ev-1)<1e-8)))
t=time.time(); A=Anchor(wstate(3),0.4); print(A.spectrum(k=2), time.time()-t)
