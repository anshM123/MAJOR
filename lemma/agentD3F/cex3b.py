import numpy as np
exec(open('cex3.py').read().split("print('norm2'")[0])
e=np.eye(3)
for i,(x,y) in enumerate([(e[2],e[0]),(e[2],e[0]),(e[2],e[1])]):
    D=contract(C,i,x,y); T=C.reshape([3]*6); Tr=np.trace(T,axis1=i,axis2=i+3).reshape(9,9)
    p=np.sum(Tr**2)/n2; bb=R(Tr,2)*np.sum(Tr**2)/n2; lam=R(D,2)
    print('site',i,'R2(D)=%.6f F_upper=%.6f'%(lam,lam*(1-p/3)-bb/15))
print('7/51=',7/51,'mu3=0.072  R3=',R(C,3))
