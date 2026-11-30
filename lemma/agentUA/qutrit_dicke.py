import numpy as np, time, sys
from core import *
def qdicke(n,ks):
    S=strings(n); return np.all(np.stack([(S==a).sum(1)==ks[a] for a in range(3)],1),1).astype(float)
for n,ks in ((3,(1,1,1)),(4,(2,1,1)),(4,(2,2,0)),(5,(2,2,1)),(5,(3,1,1))):
    t=time.time(); A=Anchor(qdicke(n,ks),0.4); sp=A.spectrum(k=1,tol=1e-8)
    print("qutrit n=%d D%s: min %.5f top(defl) %.5f [%.0fs]"%(n,ks,sp['SA'][0],sp['LA'][-1],time.time()-t),flush=True)
