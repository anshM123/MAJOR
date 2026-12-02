# verify equivalence: min over lam of Qah relates to AH slack (with alpha,beta absorbed)
import numpy as np,sys
sys.path.insert(0,'.')
from clang import *
from core import quants
rng=np.random.default_rng(3)
c=lambda: rng.standard_normal(9)+1j*rng.standard_normal(9)
u0,u1,v0,v1=c(),c(),c(),c()
t=2/3
z,e0,e1,DU,DV=quants(u0.reshape(3,3),u1.reshape(3,3),v0.reshape(3,3),v1.reshape(3,3))
# with lam_S = -conj phase of z_S, alpha=1,beta=r: Q = e0 + r^2 e1 - 2 r sum|z| + 2 t r DU DV
lam=-np.exp(-1j*np.angle(z)); r=0.7
lhs=Qah(u0,r*u1,v0,v1,lam,t); rhs=e0+r*r*e1-2*r*abs(z).sum()+2*t*r*DU*DV
print(lhs,rhs)
