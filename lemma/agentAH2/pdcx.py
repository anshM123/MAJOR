import numpy as np,itertools,sys
sys.path.insert(0,'.')
from gen import *
t=2/3
e=np.eye(3); k=lambda a,b: np.outer(e[a],e[b])
phip=(k(0,0)+k(1,1))/np.sqrt(2); phim=(k(0,0)-k(1,1))/np.sqrt(2); psip=(k(0,1)+k(1,0))/np.sqrt(2); psim=(k(0,1)-k(1,0))/np.sqrt(2)
bells=[phip,phim,psip,psim]; nm=['phi+','phi-','psi+','psi-']
def pd(U0,U1,V0,V1):
    f0,f1,f2,f12=fsg(U0,V1,U1,V0)
    gas=(f0-f1+f2-f12)/4; gsa=(f0+f1-f2-f12)/4; gaa=(f0-f1-f2+f12)/4
    g=[fsg(U,V,U,V) for U,V in [(U0,V0),(U1,V1)]]
    e_=[(t*(x@[2,-1,-1,0])+t*t*(x@[1,-1,-1,1])).real for x in g]
    return t*wedge(U0,U1)*wedge(V0,V1)+np.sqrt(max(e_[0]*e_[1],0))-(2*t*abs(gas)+2*t*abs(gsa)+(4*t+4*t*t)*abs(gaa)),(gas,gsa,gaa)
best=(9,None)
for p in itertools.product(range(4),repeat=4):
    v,g=pd(*[bells[i] for i in p])
    if v<best[0]: best=(v,[nm[i] for i in p],g)
print('PD worst Bell frame (u0,u1,v0,v1):',best)
# fixed half split on 4.1 mirror at t=1
U0,U1,V0,V1=k(0,0),k(1,0),k(0,1),k(1,1)
f=fsg(U0,V1,U1,V0); print('4.1 mirror zeta_A,zeta_B,zeta_AB',f@[1,-1,0,0],f@[1,0,-1,0],f@[1,-1,-1,1],' D1prod',D1(U0,U1)*D1(V0,V1),'D2prod',D2(U0,U1)*D2(V0,V1))
g=[fsg(U,V,U,V) for U,V in [(U0,V0),(U1,V1)]]; print(' E_A',[x@[1,-1,0,0] for x in g],'E_B',[x@[1,0,-1,0] for x in g],'E_AB',[x@[1,-1,-1,1] for x in g])
