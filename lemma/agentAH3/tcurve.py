import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, torch
from core import *
from adv import unpack
from adv2 import Rfun
f=sys.argv[1]; theta=float(sys.argv[2]) if sys.argv[2]!='None' else None
x=np.load(f); n,d=3,int(round((len(x)/8)**(1/3)))
u0,u1,v0,v1=[a.detach() for a in unpack(torch.tensor(x),n,d,theta)]
zeta,E0,E1=frame_quantities(u0,u1,v0,v1)
for t in [0.3,0.5,0.6,2/3,0.7,0.75,0.8,0.9,1.0]:
    lhs=sum(t**len(S)*abs(complex(zeta[S])) for S in zeta); en=sum(t**len(S)*np.sqrt(max(float(E0[S]*E1[S]),0)) for S in zeta)
    out=[]
    for R in ['DD','DK','DKt']:
        out.append(lhs/(t*float(Rfun(R,u0,u1,v0,v1,t))+en))
    e0=sum(t**len(S)*float(E0[S]) for S in zeta); e1=sum(t**len(S)*float(E1[S]) for S in zeta)
    ah=lhs/(t*float(Rfun('DD',u0,u1,v0,v1))+np.sqrt(e0*e1))
    print('t=%.3f SEP ratios DD %.5f DK %.5f DKt %.5f | AH ratio %.5f'%(t,*out,ah))
