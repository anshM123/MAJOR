# T7: one-sided compression (P_i (x) I) C, rank-2 P (enough for Lemma 6.1 since tau_i <= rank P = 2).
import numpy as np, sys
sys.path.insert(0,'.')
from vlib import *
from scipy.optimize import minimize
k=int(sys.argv[1]); rng=np.random.default_rng(int(sys.argv[2])); files=sys.argv[3:]
def one_best(C,i):
    best=np.inf
    for side in ('L','R'):
        def f(y):
            P=perp(y[:3]+1j*y[3:]); Cc=apply_copy(P,C,i,k,side=side); return r(Cc,k)
        U,V=ranges(C); w,v=np.linalg.eigh(red((U@U.conj().T) if side=='L' else (V@V.conj().T),i,k))
        for y0 in [np.concatenate([v[:,0].real,v[:,0].imag])]+[rng.standard_normal(6) for _ in range(3)]:
            best=min(best,minimize(f,y0,method='BFGS').fun)
    return best
Cs=[(f,np.load(f)) for f in files]+[('random',rand_rank2(3**k,rng)) for _ in range(4)]
for name,C in Cs:
    C=C/np.linalg.norm(C); r0=r(C,k)
    ob=[one_best(C,i) for i in range(k)]
    print(f"{name}: r={r0:.4e} one-sided best/r={np.array2string(np.array(ob)/r0,precision=4)}",flush=True)
