import numpy as np, sys, itertools
from tklib import *
from examples import ehat
def trpair(x,y,i,j,n):
    X=np.moveaxis(x.reshape((3,)*n),[i,j],[0,1]).reshape(9,-1); Y=np.moveaxis(y.reshape((3,)*n),[i,j],[0,1]).reshape(9,-1)
    return X.T@Y.conj()
def family(n,sg):
    al,be=np.sqrt(3)/2,0.5
    ep=lambda i,s: ehat(n,i,0,np.array([0,al,s*be]))
    hp=lambda i,s: ehat(n,i,1,np.array([al,0,s*be]))
    u=np.ones(n)/np.sqrt(n); w=np.array([(-1)**(i+1) for i in range(n)])/np.sqrt(n)
    z=sum(u[i]*ep(i,sg[0]) for i in range(n)); a=sum(w[i]*ep(i,sg[1]) for i in range(n))
    b=sum(w[i]*hp(i,sg[2]) for i in range(n)); v=-sum(u[i]*hp(i,sg[3]) for i in range(n))
    return z,b,a,v
if __name__=="__main__":
    n=int(sys.argv[1])
    for sg in itertools.product([1,-1],repeat=4):
        if sg[0]==-1: continue
        z,b,a,v=family(n,sg)
        C2=max(np.linalg.norm(trpair(z,b,i,j,n)+trpair(a,v,i,j,n)) for i,j in itertools.combinations(range(n),2))
        print(sg,"max pair trace",C2)
    al,be=np.sqrt(3)/2,0.5
    print("target t",al**4*(1-2/n),"SB",2*be**4*(1-1/n)+4*al**2*be**2/n)
    for sg in itertools.product([1,-1],repeat=4):
        if sg[0]==-1: continue
        z,b,a,v=family(n,sg)
        s,a1,b1,a2,b2=svd2(np.column_stack([z,a]),np.column_stack([b,v]))
        SB=s[0]**2*Bnorm2(a1,b1,n)+s[1]**2*Bnorm2(a2,b2,n)
        # t via (C) needs T_i; cheap: t = s1^2 sum_{|J|>=2} (-1)^J ||Tr_J D1||^2 = s1^2(||B||^2 -1 + ||T(D1)||^2)
        TD=sum(np.linalg.norm(tr_site(a1,b1,i,n))**2 for i in range(n))
        t=s[0]**2*(Bnorm2(a1,b1,n)-1+TD)
        print(sg,"s",np.round(s,4),"t",round(t,6),"SB",round(SB,6))
