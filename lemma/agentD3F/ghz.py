import numpy as np, sys
exec(open('d3chk.py').read().split("for name,C in")[0])
mu2,mu3=0.12,0.072
for sgn in [1,-1]:
    a=ket(0,0,0);b=ket(1,1,1);C=np.outer(a,a)+sgn*np.outer(b,b); n2=np.sum(C**2)
    print('sign',sgn,'R3=',R(C,3))
    for i in range(1):
        T=C.reshape([3]*6); Tr=np.trace(T,axis1=i,axis2=i+3).reshape(9,9)
        p=np.sum(Tr**2)/n2; b_=R(Tr,2)*np.sum(Tr**2)/n2; lam=lam_rank1(C,i,40)
        F=lam*(1-p/3)-b_/15
        print('  p=%.4f b=%.4f lam=%.4f F=%.5f mu3=%.3f'%(p,b_,lam,F,mu3))
