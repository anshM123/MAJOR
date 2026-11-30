# pencil ball B_m = {(al,be): N(al E^{(x)m} + be I) <= 1}, E = I - sF per site. radial function r_m(theta)=1/N.
import numpy as np, itertools, sys
from unlib import apply_swapfun, prodnorm
d=3; s=float(eval(sys.argv[1])); ms=[int(t) for t in sys.argv[2].split(',')]
def lamE(m,al,be):
    lam={}
    for r in range(m+1):
        for J in itertools.combinations(range(m),r): lam[frozenset(J)]=al*(-s)**r
    lam[frozenset()]+=be; return lam
th0=np.arctan2(1-1/s,1/s)   # direction of Gamma_s = (1/s)E - (1/s-1)I
for th in sorted(set(np.round(np.r_[np.linspace(-np.pi,np.pi,13)[:-1],th0],6))):
    row=[]
    for m in ms:
        lam=lamE(m,np.cos(th),np.sin(th)); row.append(1/prodnorm(lambda z,n,d: apply_swapfun(lam,z,n,d),m,d,starts=6))
    print('theta %+.4f'%th,('<- Gamma_s dir, |(2,-1)|=%.4f'%np.hypot(1/s,1-1/s)) if abs(th-th0)<1e-6 else '',' r_m:',np.round(row,5),flush=True)
