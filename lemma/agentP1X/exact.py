# is -kappa(X,Y) equal to min_G ell_A(X G Y^dag)/|det G| ?
import sys; sys.path.insert(0,'.')
from opt import *
def kappa(X,Y): return 0.5*nrm(Tm(X,X))*nrm(Tm(Y,Y))-0.5*abs(dp(Sm(X,X),Sm(Y,Y)))
def mG(X,Y,rng,ns=6):
    best=1e9
    def o(p):
        G=(p[:4]+1j*p[4:]).reshape(2,2); d=abs(np.linalg.det(G))
        return ellA(X@G,Y)/max(d,1e-12)
    for s in range(ns):
        r=minimize(o,rng.standard_normal(8),method='BFGS'); best=min(best,r.fun)
    return best
rng=np.random.default_rng(5)
for it in range(8):
    X,Y=rnd(rng),rnd(rng)
    print('%.6f  %.6f  P1:%.6f'%(mG(X,Y,rng),-kappa(X,Y),-0.5*nrm(Tm(X,X))*nrm(Tm(Y,Y))))
print('--- compare with Wootters -2 c c')
def cw(X):
    s=np.linalg.svd(Tm(X,X)/2,compute_uv=False); return s[0]-s[1]
rng=np.random.default_rng(5)
for it in range(8):
    X,Y=rnd(rng),rnd(rng)
    print('%.6f  W:%.6f  P1x:%.6f'%(mG(X,Y,rng),-2*cw(X)*cw(Y),-kappa(X,Y)))
