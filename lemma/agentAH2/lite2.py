import numpy as np,sys
sys.path.insert(0,'.')
from gen import *
from scipy.optimize import minimize
dA,dB=int(sys.argv[1]),int(sys.argv[2]); starts=int(sys.argv[3]); rng=np.random.default_rng(int(sys.argv[4]))
m=dA*dB
def sl(p):
    q=p[:4*m]+1j*p[4*m:]; U0,U1,V0,V1=[q[m*k:m*k+m].reshape(dA,dB) for k in range(4)]
    f=fsg(U0,V1,U1,V0); z1,z2,z12=f@[1,-1,0,0],f@[1,0,-1,0],f@[1,-1,-1,1]
    g=[fsg(U,V,U,V) for U,V in [(U0,V0),(U1,V1)]]
    E0=[(x@[2,-1,-1,0]).real for x in g]; E12=[(x@[1,-1,-1,1]).real for x in g]
    E1=[(x@[1,-1,0,0]).real for x in g]; E2=[(x@[1,0,-1,0]).real for x in g]; D=D1(U0,U1)*D1(V0,V1)+D2(U0,U1)*D2(V0,V1)
    s=D+np.sqrt(max(E1[0]*E1[1],0))+np.sqrt(max(E2[0]*E2[1],0))+np.sqrt(max(E12[0]*E12[1],0))-abs(z1)-abs(z2)-abs(z12)
    N=np.prod([np.linalg.norm(X) for X in (U0,U1,V0,V1)])
    return s/N
best=9
for s in range(starts):
    r=minimize(sl,rng.standard_normal(8*m),method='L-BFGS-B',options={'maxiter':3000}); best=min(best,r.fun)
print('IIprime dA=%d dB=%d'%(dA,dB),best)
