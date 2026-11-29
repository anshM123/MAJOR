import numpy as np, sys, time, warnings; warnings.filterwarnings('ignore')
from sdp import Problem
from sdp_flag2 import solve
import g01_flag as g
d=3; P=Problem(d)
G=g.flags(d,3,3)+[(1,b,1,e) for b in (-0.62,-0.545,-0.47) for e in (0.95,1.24,1.6)]
for al in [float(v) for v in sys.argv[1].split(',')]:
    t0=time.time(); st,lam=solve(P,al,G)
    sup=None if lam is None else [(tuple(np.round(G[i],3)),round(lam[i],4)) for i in range(len(G)) if lam[i]>1e-4]
    print("FLAG2-local T=%d alpha=%.4f %s (%.0fs) support=%s"%(len(G),al,st,time.time()-t0,sup),flush=True)
