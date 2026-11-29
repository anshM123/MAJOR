import numpy as np, sys, warnings
warnings.filterwarnings('ignore')
from sdp import Problem, params
d=int(sys.argv[1]); P=Problem(d)
for alpha in [-1/d+0.002, -1/d-0.002, -1/d-0.01, -1/d-0.03, -1/d-0.06, -0.5]:
    best=None
    for b in np.linspace(-1,-0.0,101):
        if b>=alpha: continue  # e>0 needs b<alpha
        a,bb,c,e = params(d,alpha,b)
        t,q,st = P.solve(a,bb,c,e)
        if t is not None and (best is None or t>best[0]): best=(t,b,e,st)
    print("alpha=%.4f best t=%s"%(alpha,best),flush=True)
