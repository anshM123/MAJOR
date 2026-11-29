import numpy as np, sys, warnings; warnings.filterwarnings('ignore')
from sdp import Problem
from sdp_flag import solve, gens_ext
d=int(sys.argv[1]); P=Problem(d); G=gens_ext(d)
if len(sys.argv)>2 and sys.argv[2]=='plus':
    G = G + [(1,-0.5452,1,1.2415),(1,-0.7,1,0.8),(1,-0.4,1,2.0)]
lo,hi=-0.1,-0.45
for it in range(int(sys.argv[3]) if len(sys.argv)>3 else 12):
    mid=(lo+hi)/2
    try: tv,lam,st=solve(P,mid,G,pure=True)
    except Exception as ex: st='err'
    print("alpha=%.5f %s lam=%s"%(mid,st,None if st!='optimal' else np.round(lam,4)),flush=True)
    if st in ('optimal',): lo=mid
    else: hi=mid
print("RESULT d=%d T=%d flagged pure-feasibility threshold ~ %.5f"%(d,len(G),lo))
