import numpy as np, sys, time, warnings; warnings.filterwarnings('ignore')
from sdp import Problem
from sdp_flag import solve
import g01_flag as g
d=3; P=Problem(d); nb=int(sys.argv[2]); G=g.flags(d,nb,nb)
al=float(sys.argv[1]); t0=time.time()
tv,lam,st=solve(P,al,G,pure=True)
print("FULL flagged SDP T=%d alpha=%.4f %s (%.0fs) lam=%s"%(len(G),al,st,time.time()-t0,None if lam is None else np.round(lam,4)),flush=True)
