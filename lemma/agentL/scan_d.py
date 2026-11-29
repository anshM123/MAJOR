import numpy as np, sys, warnings
warnings.filterwarnings('ignore')
from sdp import Problem, params
d=int(sys.argv[1]); P=Problem(d)
alphas=[float(x) for x in sys.argv[2].split(',')]
for alpha in alphas:
    best=None
    for b in np.linspace(-1,alpha,int(sys.argv[3]) if len(sys.argv)>3 else 41)[:-1]:
        a,bb,c,e = params(d,alpha,b)
        t,q,st = P.solve(a,bb,c,e)
        if t is not None and (best is None or t>best[0]): best=(float(t),round(b,4),round(e,4),st)
    print("d=%d alpha=%.5f (alpha*d=%.4f) best t=%s"%(d,alpha,alpha*d,best),flush=True)
