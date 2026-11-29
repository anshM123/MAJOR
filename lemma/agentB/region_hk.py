# region of (h,k): h (x) Phi^n + k (x) Psi^n positive on real rank-one, per direction
import numpy as np,sys
sys.path.insert(0,'.')
from lib import *
rng=np.random.default_rng(5)
def minval(h,k,n,restarts=6):
    terms=[(1.,[h]+[PHI]*n),(1.,[k]+[PSI]*n)]
    v,_,_=minimize(n+1,terms,restarts=restarts,iters=300,rng=rng)
    return v
def maxstep(h0,k0,dh,dk,n,lo=0,hi=4):
    if minval(np.add(h0,np.multiply(hi,dh)),np.add(k0,np.multiply(hi,dk)),n)>-1e-9: return hi
    for _ in range(25):
        mid=(lo+hi)/2
        if minval(np.add(h0,np.multiply(mid,dh)),np.add(k0,np.multiply(mid,dk)),n)>-1e-9: lo=mid
        else: hi=mid
    return lo
h0=np.array(PHI); k0=np.array(PSI)
dirs=[]
for j in range(8):
    d=rng.standard_normal(6); d/=np.linalg.norm(d); dirs.append(d)
for j,d in enumerate(dirs):
    row=[]
    for n in [0,1,2]:
        row.append(maxstep(h0,k0,d[:3],d[3:],n))
    print(j,np.round(d,3),np.round(row,5),flush=True)
