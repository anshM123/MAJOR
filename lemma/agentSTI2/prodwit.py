"""Search a structured (2-qubit, real) witness at the product point (d^2=1/2, b1=b2=0.6) of the n=2 (d,beta) fibre."""
import sys; sys.path.insert(0,'.')
import numpy as np
from scipy.optimize import minimize
from lib2 import *
from ov2 import overlap
from env3 import solve as solve9
emb=np.zeros((9,4)); 
for k,(a,b) in enumerate([(0,0),(0,1),(1,0),(1,1)]): emb[3*a+b,k]=1
def C_from(y, real=True):
    if real: U=y[:8].reshape(4,2); V=y[8:16].reshape(4,2)
    else: U=(y[:8]+1j*y[8:16]).reshape(4,2); V=(y[16:24]+1j*y[24:32]).reshape(4,2)
    return emb@(U@V.conj().T)@emb.T
def x_of(C):
    u,s,vh=np.linalg.svd(C); U=u[:,:2]*np.sqrt(s[:2]); V=vh[:2].conj().T*np.sqrt(s[:2])
    return np.concatenate([U.real.ravel(),U.imag.ravel(),V.real.ravel(),V.imag.ravel()])
rng=np.random.default_rng(0); best=None
for real in (True,False):
    for t in range(30):
        y0=rng.standard_normal(16 if real else 32)
        # optimise in the full 9x9 parametrisation but starting from the qubit start; then check qubit support
        x=solve9(0.5,0.6,'eq',x_of(C_from(y0,real)),seed=t)
        C,_,_=C_of(x); C=C/np.sqrt(np.vdot(C,C).real); q=quants(C); ov=overlap(C,starts=30,iters=80)[0]
        ok=abs(1-ov-0.5)<1e-6 and abs(q['b1']-0.6)<1e-6 and abs(q['b2']-0.6)<1e-6
        if ok and (best is None or q['R']<best[0]): best=(q['R'],C)
    print('real' if real else 'complex','best R/mu2',best[0]/MU2,flush=True)
np.save('prodwit_n2.npy',best[1])
