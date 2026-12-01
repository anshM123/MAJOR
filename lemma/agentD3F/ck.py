import numpy as np, sys
sys.argv=['x']
exec(open('d3chk.py').read().split("for name,C in")[0])
def Ck(k):
    x=k*ket(0,0,0)-ket(1,1,0); y=k*ket(1,0,0)-ket(0,0,2)-ket(2,1,1)
    return np.outer(x,x)+np.outer(y,y)
mu3=0.072
for k in [5,10,20]:
    C=Ck(k); n2=np.sum(C**2); print('k',k,'R3/mu3=%.6f'%(R(C,3)/mu3))
    for i in range(3):
        T=C.reshape([3]*6); Tr=np.trace(T,axis1=i,axis2=i+3).reshape(9,9)
        p=np.sum(Tr**2)/n2; b=R(Tr,2)*np.sum(Tr**2)/n2
        lam=lam_rank1(C,i,trials=60)
        F=lam*(1-p/3)-b/15
        print('  site',i,'p=%.5f b=%.5f lam_r1=%.6f F=%.7f  F/mu3=%.5f'%(p,b,lam,F,F/mu3))
