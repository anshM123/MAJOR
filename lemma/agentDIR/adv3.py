import numpy as np, sys
from scipy.optimize import minimize
exec(open('frame.py').read().split("def ket(")[0])
n=int(sys.argv[1]); seed=int(sys.argv[2]); rng=np.random.default_rng(seed); mu=r**n/3; D=3**n
def unpack(p):
    p=p[:4*D]+1j*p[4*D:]; X=p[:2*D].reshape(D,2); Y=p[2*D:].reshape(D,2); return X@Y.conj().T
def gap(C,starts=4,V0=None):
    Uf,S,Vh=np.linalg.svd(C); U=Uf[:,:2]; W=(Vh[:2].conj().T)*S[:2]; N=np.sum(abs(C)**2)
    q=qform(U,W,n)
    best=np.inf; bp=None
    inits=[rng.standard_normal(4) for _ in range(starts)]+([V0] if V0 is not None else [])
    for p0 in inits:
        rr=minimize(lambda p: qform(U@unitary(p),W@unitary(p),n,True),p0,method='Nelder-Mead',options={'xatol':1e-7,'fatol':1e-10})
        if rr.fun<best: best,bp=rr.fun,rr.x
    return (3*q-best)/N/mu, q/N/mu
worst=(9,None)
for t in range(int(sys.argv[3])):
    p=rng.standard_normal(8*D)
    f=lambda p: gap(unpack(p),2)[0]
    res=minimize(f,p,method='Powell',options={'maxiter':4000,'xtol':1e-4,'ftol':1e-7})
    g,R=gap(unpack(res.x),12)
    print('start',t,'min (3q-min q\')/mu =%.5f  R/mu=%.4f'%(g,R),flush=True)
    if g<worst[0]: worst=(g,res.x)
np.save(f'worst_n{n}_s{seed}.npy',worst[1])
