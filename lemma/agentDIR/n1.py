import numpy as np
from scipy.optimize import minimize
exec(open('frame.py').read().split("def ket(")[0])
rng=np.random.default_rng(5); n=1; mu=0.2
def gap(p):
    p=p[:12]+1j*p[12:]; C=p[:6].reshape(3,2)@p[6:].reshape(3,2).conj().T
    Uf,S,Vh=np.linalg.svd(C); U=Uf[:,:2]; W=(Vh[:2].conj().T)*S[:2]; N=np.sum(abs(C)**2)
    q=qform(U,W,1); best=min(minimize(lambda v: qform(U@unitary(v),W@unitary(v),1,True),rng.standard_normal(4),method='Nelder-Mead').fun for _ in range(6))
    return (3*q-best)/N/mu
best=9
for t in range(15):
    r_=minimize(gap,rng.standard_normal(24),method='Powell'); best=min(best,r_.fun)
print('n=1 min (3q-min q\')/mu =',best)
