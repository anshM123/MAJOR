import numpy as np, sys
exec(open('d3chk.py').read().split("for name,C in")[0])
u=25*ket(0,0,0)+ket(2,0,0)+ket(0,2,0)+5*ket(0,1,2)
v=25*ket(1,1,1)+5*ket(2,0,1)+5*ket(0,2,1)+ket(1,1,2)
a=5*ket(0,0,0)+ket(0,1,1); b=5*ket(1,1,1)+ket(0,0,1)
C=np.outer(u,a)+np.outer(v,b); n2=np.sum(C**2)
print('norm2',n2,'R3',R(C,3),'639/3320=',639/3320)
for i in range(3):
    T=C.reshape([3]*6); Tr=np.trace(T,axis1=i,axis2=i+3).reshape(9,9)
    p=np.sum(Tr**2)/n2; bb=R(Tr,2)*np.sum(Tr**2)/n2; lam=lam_rank1(C,i,80)
    print(' site',i,'p=%.6f b=%.6f lam_r1=%.6f F=%.6f'%(p,bb,lam,lam*(1-p/3)-bb/15))
print('mu3',0.072)
