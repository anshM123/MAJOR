import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentLIFT")
import numpy as np
from ahcore import *
# pattern-absolute: c_T = <Y|Q_T|Y'>, Q_T exact antisym pattern. c_T via Mobius: <Y|P_A^S|Y'> = sum_{T>=S} c_T
def pah_slack(u0,u1,v0,v1):
    n=int(round(np.log(len(u0))/np.log(3)))
    zd,e0,e1,DU,DV=quantities(u0,u1,v0,v1)
    Ks=subsets(n)
    # a_S = <Y|P_A^S|Y'> = z_S/(2t)^|S|  (P_A^S on S, I elsewhere)
    a={S:(zd[S] if sum(S)>0 else np.vdot(np.kron(u0,v1),np.kron(u1,v0)))/(2*t)**sum(S) for S in Ks}
    # c_T = sum_{S>=T} (-1)^{|S|-|T|} a_S
    lam=1+2*t; tot=0
    for T in Ks:
        cT=sum((-1)**(sum(S)-sum(T))*a[S] for S in Ks if all(S[j]>=T[j] for j in range(n)))
        tot+=(lam**sum(T)-1)*abs(cT)
    return t*DU*DV+np.sqrt(e0*e1)-tot
phi=np.zeros(9,complex);phi[0]=phi[4]=1/np.sqrt(2); psi=np.zeros(9,complex);psi[1]=psi[3]=1/np.sqrt(2)
print('bell PAH',pah_slack(phi,psi,psi,phi))
rng=np.random.default_rng(1)
for n in [2,3]:
    print(n,min(pah_slack(*[rand(3**n,rng) for _ in range(4)]) for _ in range(30)))
