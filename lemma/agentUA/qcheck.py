import numpy as np, time
from core import *
for n in (2,3,4,5,6):
    for k in range(1,n):
        v=dicke(n,k,d=2)
        t=time.time(); A=Anchor(v,0.4,d=2); sp=A.spectrum(k=1,tol=1e-9)
        print("qubit n=%d D(n,%d): min %.5f top(defl) %.5f  %.1fs"%(n,k,sp['SA'][0],sp['LA'][-1],time.time()-t),flush=True)
