import numpy as np, time
from core import *
for n in (4,5):
    for name,v in (("W",wstate(n)),("D2",dicke(n,2)),("GHZ",ghz(n))):
        t=time.time(); A=Anchor(v,0.4); t1=time.time()-t
        sp=A.spectrum(k=2,tol=1e-7)
        print(n,name,"Gmin=%.4f"%A.Gmin,"top(defl)",sp['LA'],"bottom",sp['SA'],"build %.1fs total %.1fs"%(t1,time.time()-t),flush=True)
