import numpy as np, sys, r4_mult as R
rng=np.random.default_rng(1); R.rng=rng
def srmin(X,dA,dB,r,starts=30): return -R.srnorm(-X,dA,dB,r,starts=starts)
dy=3; om=np.eye(3).reshape(-1)/np.sqrt(3); W=np.eye(9)-1.5*np.outer(om,om)
for trial in range(10):
    G=rng.standard_normal((dy*dy,dy*dy))+1j*rng.standard_normal((dy*dy,dy*dy)); H=(G+G.conj().T)/2
    if rng.uniform()<0.5:
        phi=rng.standard_normal(dy*dy)+1j*rng.standard_normal(dy*dy); phi/=np.linalg.norm(phi); H=H-8*np.outer(phi,phi.conj())
    m2=srmin(H,dy,dy,2,starts=40); Y=H-m2*np.eye(dy*dy)
    D=3*dy
    Z=np.kron(W,Y).reshape(3,3,dy,dy,3,3,dy,dy).transpose(0,2,1,3,4,6,5,7).reshape(D*D,D*D)
    z2=srmin(Z,D,D,2,starts=40)
    if trial in (0,8,9):
        R.rng=np.random.default_rng(99)
        m2b=srmin(Y,dy,dy,2,starts=400)
        print(trial,"recheck m2(Y) with 400 starts:",m2b," m2(WxY)=",z2, " m1(Y)=",srmin(Y,3,3,1,starts=100))
        R.rng=rng
