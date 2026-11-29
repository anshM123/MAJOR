import numpy as np, sys, time
from g01_flag import feas, flags
d=3; G=flags(d, 9, 9)
for al in [float(x) for x in sys.argv[1].split(',')]:
    t0=time.time(); st,lam=feas(d,al,G)
    sup=None if lam is None else [(tuple(np.round(G[i],3)),round(lam[i],4)) for i in range(len(G)) if lam[i]>1e-4]
    print("alpha=%.4f %s (%.0fs) support=%s"%(al,st,time.time()-t0,sup),flush=True)
