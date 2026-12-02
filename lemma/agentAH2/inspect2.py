import numpy as np, sys
sys.path.insert(0,'.')
from core import *
from adv2 import unpack
p=np.load(sys.argv[1]); cu,cv=float(sys.argv[2]),float(sys.argv[3]); U0,U1,V0,V1=unpack(p,cu,cv)
z,e0,e1,DU,DV=quants(U0,U1,V0,V1)
print('z',np.round(z,5),'|z|',np.round(abs(z),5),'phases',np.round(np.angle(z),4))
print('e0 e1',e0,e1,'DU DV',DU,DV,'tDD',t*DU*DV,'sqrt',np.sqrt(e0*e1),'slack',ahslack(U0,U1,V0,V1))
for nm,X in zip(['U0','U1','V0','V1'],[U0,U1,V0,V1]): print(nm,'sv',np.round(np.linalg.svd(X,compute_uv=False),4))
print('<u0,v0>',np.vdot(U0,V0),'<u1,v1>',np.vdot(U1,V1),'<u0,v1>',np.vdot(U0,V1),'<u1,v0>',np.vdot(U1,V0))
