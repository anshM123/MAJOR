import numpy as np, sys
sys.path.insert(0,'.')
from core import *
def unpack(p):
    p=p[:36]+1j*p[36:]
    M=[p[9*k:9*k+9].reshape(3,3) for k in range(4)]
    return [X/np.linalg.norm(X) for X in M]
p=np.load(sys.argv[1]); U0,U1,V0,V1=unpack(p)
z,e0,e1,DU,DV=quants(U0,U1,V0,V1)
print('z',np.round(z,5),'|z|',np.round(abs(z),5),'phases',np.round(np.angle(z),4))
print('e0 e1',e0,e1,'DU DV',DU,DV,'tDD',t*DU*DV,'sqrt',np.sqrt(e0*e1))
for nm,X in zip(['U0','U1','V0','V1'],[U0,U1,V0,V1]): print(nm,'sv',np.round(np.linalg.svd(X,compute_uv=False),4))
print('<u0,u1>',np.vdot(U0,U1),'<v0,v1>',np.vdot(V0,V1),'<u0,v0>',np.vdot(U0,V0),'<u1,v1>',np.vdot(U1,V1))
