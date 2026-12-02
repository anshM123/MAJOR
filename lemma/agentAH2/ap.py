import numpy as np,sys
sys.path.insert(0,'.')
from gen import *
from scipy.optimize import minimize
dA,dB=int(sys.argv[1]),int(sys.argv[2]); starts=int(sys.argv[3]); rng=np.random.default_rng(int(sys.argv[4]))
m=dA*dB
def sl(p):
    q=p[:4*m]+1j*p[4*m:]; U0,U1,V0,V1=[q[m*k:m*k+m].reshape(dA,dB) for k in range(4)]
    w1=(fsg(U0,V1,U1,V0)@np.array([1,-1,0,0]))
    E=[(fsg(U,V,U,V)@np.array([1,-1,0,0])).real for U,V in [(U0,V0),(U1,V1)]]
    N=np.prod([np.linalg.norm(X) for X in (U0,U1,V0,V1)])
    return (D1(U0,U1)*D1(V0,V1)+np.sqrt(max(E[0],0)*max(E[1],0))-abs(w1))/N
best=9
for s in range(starts):
    r=minimize(sl,rng.standard_normal(8*m),method='L-BFGS-B'); best=min(best,r.fun)
print('AP dA=%d dB=%d'%(dA,dB),best)
