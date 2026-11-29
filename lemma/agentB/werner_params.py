# per-site Werner params: crossed form <uv|G|uv> +- <uu|G|vv>, G = (x) (I - t_s F)
# map form: Phi_t = D - t id, Psi_t = id - t T
import numpy as np,sys
sys.path.insert(0,'.')
from lib import *
rng=np.random.default_rng(7)
def terms(ts,s):
    return [(1.,[(1.,-t,0.) for t in ts]),(s,[(0.,1.,-t) for t in ts])]
def mv(ts,s,restarts=8):
    return minimize(len(ts),terms(ts,s),restarts=restarts,iters=400,rng=rng)[0]
def tmax(tfix,s,lo=0.,hi=3.):
    for _ in range(22):
        mid=(lo+hi)/2
        if mv(tfix+[mid],s)>-1e-10: lo=mid
        else: hi=mid
    return lo
if __name__=="__main__":
 for s in [1,-1]:
     print('sign',s)
     print(' n=1 tmax',tmax([],s))
     for t1 in [0.,0.25,0.5,0.6,0.75,0.9,1.0]:
         print(' n=2 t1=',t1,' t2max=',round(tmax([t1],s),5),flush=True)
 