import numpy as np, sys, time
import g01_flag as g
d=3; G=g.flags(d, int(sys.argv[2]), int(sys.argv[2]))
al=float(sys.argv[1]); t0=time.time(); st,lam=g.feas(d,al,G)
sup=None if lam is None else [(tuple(np.round(G[i],3)),round(lam[i],4)) for i in range(len(G)) if lam[i]>1e-4]
print("T=%d alpha=%.4f %s (%.0fs) support=%s"%(len(G),al,st,time.time()-t0,sup),flush=True)
