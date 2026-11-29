"""max over rank-2 C of sum_i ||Tr_i C||^2/||C||^2 (first-order part of Conjecture M; claim <= k+1)."""
import numpy as np, sys
from scipy.optimize import minimize
d=3
for k in [2,3,4]:
    m=d**k; rng=np.random.default_rng(k)
    def f(p):
        U=(p[:2*m]+1j*p[2*m:4*m]).reshape(m,2); V=(p[4*m:6*m]+1j*p[6*m:]).reshape(m,2); C=(U@V.conj().T).reshape((d,)*(2*k))
        s=0
        for i in range(k):
            s+=np.sum(abs(np.trace(C,axis1=i,axis2=k+i))**2)
        return -s/np.sum(abs(C)**2)
    best=min(minimize(f,rng.standard_normal(8*m),method='L-BFGS-B').fun for _ in range(8))
    print(k,'max sum_i |Tr_i C|^2/|C|^2 =',-best,' claim k+1 =',k+1,flush=True)
