# R^(n) = {(h,k) covariant on an ancilla qutrit : h(x)Phi^n + k(x)Psi^n positive on real rank one}
# radial steps from the interior point (D,0) in random directions, n = 0..3
import numpy as np,sys
sys.path.insert(0,'.')
from lib import *
rng=np.random.default_rng(21)
def ok(h,k,n,restarts):
    terms=[(1.,[tuple(h)]+[PHI]*n),(1.,[tuple(k)]+[PSI]*n)]
    return minimize(n+1,terms,restarts=restarts,iters=300,rng=rng)[0]>-1e-10
def step(d,n,restarts):
    h0=np.array([1.,0,0]); k0=np.zeros(3)
    lo,hi=0.,8.
    if ok(h0+hi*d[:3],k0+hi*d[3:],n,restarts): return hi
    for _ in range(16):
        mid=(lo+hi)/2
        if ok(h0+mid*d[:3],k0+mid*d[3:],n,restarts): lo=mid
        else: hi=mid
    return lo
dirs=[rng.standard_normal(6) for _ in range(10)]
dirs=[d/np.linalg.norm(d) for d in dirs]
for j,d in enumerate(dirs):
    row=[step(d,n,[6,6,5,2][n]) for n in [0,1,2,3]]
    print(j,np.round(d,3),np.round(row,4),flush=True)
