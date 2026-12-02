import sys; sys.path.insert(0,'.')
import numpy as np, o1lib as L
c=np.array([np.cos(1.18),np.sin(1.18)])
p0=np.array([1,0,0,0.]); c0=np.kron(c,c)
p1=np.array([1,-.36,-.36,.33]); p1/=np.linalg.norm(p1)
c1=np.array([-.13,.05,.05,1]); c1/=np.linalg.norm(c1)
for t in [1,0.99,2/3]:
    q=L.quantities(*[np.asarray(v,complex).reshape(2,2) for v in (p0,p1,c0,c1)],2,2,t)
    print(t, q['gap'])
