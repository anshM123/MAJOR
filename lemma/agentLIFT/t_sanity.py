import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentLIFT")
import numpy as np
from ahcore import *
rng=np.random.default_rng(0)
# Bell frame n=2
phi=np.zeros(9,complex);phi[0]=phi[4]=1/np.sqrt(2); psi=np.zeros(9,complex);psi[1]=psi[3]=1/np.sqrt(2)
zd,e0,e1,DU,DV=quantities(phi,psi,psi,phi)
print('bell',{k:np.round(v,4) for k,v in zd.items()},e0,e1,DU,DV, ah_slack(phi,psi,psi,phi))
# block obstruction n=3
n=3
u0=ket([0]*n);u1=ket([0]*(n-1)+[1]);v0=ket([1]*(n-1)+[0]);v1=ket([1]*n)
print('block',ah_slack(u0,u1,v0,v1), (1-t)*((1+t)**(n-1)-1))
# random
for n in [1,2,3]:
    m=min(ah_slack(*[rand(3**n,rng) for _ in range(4)])[0] for _ in range(20)); print(n,m)
