import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, torch
from core import *
from adv import unpack
f=sys.argv[1]; theta=float(sys.argv[2]) if len(sys.argv)>2 and sys.argv[2]!='None' else None
x=np.load(f); n,d=3,int(round((len(x)/8)**(1/3)))
u0,u1,v0,v1=[a.detach().numpy() for a in unpack(torch.tensor(x),n,d,theta)]
zeta,E0,E1=frame_quantities(u0,u1,v0,v1)
names={S:''.join('ABC'[j] for j in S) for S in zeta}
for S in zeta: print(names[S], 'zeta',np.round(zeta[S],5),'|z|',round(abs(zeta[S]),5),'E0',round(E0[S],5),'E1',round(E1[S],5))
DU=Dcomp(u0,u1); DV=Dcomp(v0,v1)
for K in DU: print('D^',names.get(K,K), round(np.sqrt(DU[K]),5), round(np.sqrt(DV[K]),5))
print('DU,DV',np.sqrt(wedge2(u0,u1)),np.sqrt(wedge2(v0,v1)))
for nm,v in [('u0',u0),('u1',u1),('v0',v0),('v1',v1)]:
    # Schmidt across each site
    print(nm,[np.round(np.linalg.svd(np.moveaxis(v,j,0).reshape(d,-1),compute_uv=False),4) for j in range(3)])
print('overlaps |<u0,u1>|,|<v0,v1>|,|<u0,v0>|,|<u1,v1>|', abs(np.vdot(u0,u1)),abs(np.vdot(v0,v1)),abs(np.vdot(u0,v0)),abs(np.vdot(u1,v1)))
