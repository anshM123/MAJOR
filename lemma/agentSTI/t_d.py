import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentSTI")
import numpy as np, time
from sti import *
rng=np.random.default_rng(2)
# tilted spectator
P=np.diag([1,1,0]).astype(complex)
for th in (0.1,0.5,np.pi/2):
    a=np.array([1,0,0],complex); b=np.array([np.cos(th),np.sin(th),0],complex)
    C=np.kron(P,np.outer(a,b.conj())).reshape((3,)*4)
    v1,_=sup_overlap(C); v2=sup2_batch(C[None])[0]
    print(th, Rn(C)/mu(2), 1+2/3*np.sin(th)**2, 'sup',v1,v2,((1+np.cos(th))/2)**2)
C=from_vecs([ket('00'),ket('11')],[ket('00'),-ket('11')],2); print('GHZ2-',sup_overlap(C)[0],sup2_batch(C[None])[0])
# random: compare general vs batched
Cs=[]
for _ in range(20):
    u=[rng.standard_normal(9)+1j*rng.standard_normal(9) for _ in range(2)]
    v=[rng.standard_normal(9)+1j*rng.standard_normal(9) for _ in range(2)]
    Cs.append(from_vecs(u,v,2))
Cs=np.array(Cs)
t=time.time(); b=sup2_batch(Cs,restarts=8); print('batch',time.time()-t)
t=time.time(); g=[sup_overlap(C,restarts=40)[0] for C in Cs]; print('gen',time.time()-t)
print(np.max(np.abs(b-np.array(g))), np.c_[b,g][:5])
