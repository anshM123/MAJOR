# finer scan of pencil radial function between the shrinking direction and the Gamma_s direction (s from argv)
import numpy as np, itertools, sys
from unlib import apply_swapfun, prodnorm
d=3; s=float(eval(sys.argv[1])); ms=[int(t) for t in sys.argv[2].split(',')]
def lamE(m,al,be):
    lam={}
    for r in range(m+1):
        for J in itertools.combinations(range(m),r): lam[frozenset(J)]=al*(-s)**r
    lam[frozenset()]+=be; return lam
for ratio in [float(t) for t in sys.argv[3].split(',')]:   # be/al with al>0
    th=np.arctan2(ratio,1.); row=[]
    for m in ms:
        lam=lamE(m,np.cos(th),np.sin(th)); row.append(1/prodnorm(lambda z,n,d: apply_swapfun(lam,z,n,d),m,d,starts=6))
    print('be/al %+.3f'%ratio,' r_m:',np.round(row,5),flush=True)
