import numpy as np,sys
sys.path.insert(0,'.')
from gen import *
from scipy.optimize import minimize
dA,dB=int(sys.argv[1]),int(sys.argv[2]); t=float(sys.argv[3]); starts=int(sys.argv[4]); rng=np.random.default_rng(int(sys.argv[5]))
m=dA*dB
def sl(p):
    q=p[:4*m]+1j*p[4*m:]; U0,U1,V0,V1=[q[m*k:m*k+m].reshape(dA,dB) for k in range(4)]
    U1=U1-np.vdot(U0,U1)/np.vdot(U0,U0)*U0*0.5; V1=V1-np.vdot(V0,V1)/np.vdot(V0,V0)*V0*0.5
    z=secs(fsg(U0,V1,U1,V0),t); e=[secs(fsg(U,V,U,V),t).sum().real for U,V in [(U0,V0),(U1,V1)]]
    N=np.prod([np.linalg.norm(X) for X in (U0,U1,V0,V1)])
    return (t*wedge(U0,U1)*wedge(V0,V1)+np.sqrt(max(e[0],0)*max(e[1],0))-np.abs(z).sum())/N
best=9
for s in range(starts):
    r=minimize(sl,rng.standard_normal(8*m),method='L-BFGS-B',options={'maxiter':3000}); best=min(best,r.fun)
print('AH dA=%d dB=%d t=%g'%(dA,dB,t),best)
