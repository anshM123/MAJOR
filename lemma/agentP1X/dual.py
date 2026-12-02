import sys; sys.path.insert(0,'.')
import numpy as np; from core import *
def dual(X,Y):
    Xs,Ys=slices_B(X),slices_B(Y)   # X_s : A x L
    Xp=np.zeros((4,2),complex); Yp=np.zeros((4,2),complex)
    for l in range(2):
        for t in range(2):
            Xp[2*l+t,:]=adj(Ys[t])[l,:]
            Yp[2*l+t,:]=Xs[t][:,l].conj()
    return Xp,Yp
if __name__=="__main__":
    rng=np.random.default_rng(3)
    for it in range(4):
        X,Y=rnd(rng),rnd(rng); Xp,Yp=dual(X,Y)
        print('ellA',ellA(X,Y),'dual',ellA(Xp,Yp),' p1x',p1xA(X,Y),p1xA(Xp,Yp))
        print('  |T||T|',nrm(Tm(X,X))*nrm(Tm(Y,Y)),nrm(Tm(Xp,Xp))*nrm(Tm(Yp,Yp)),
              ' |<S,S>|',abs(dp(Sm(X,X),Sm(Y,Y))),abs(dp(Sm(Xp,Xp),Sm(Yp,Yp))),' |<R,R>|',abs(dp(Rm(X,X),Rm(Y,Y))),
              ' |<R,Rbar>|',abs(dp(Rm(X,X),Rm(Y,Y).conj())),abs(dp(Rm(X,X),adj(Rm(Y,Y)).conj())))
