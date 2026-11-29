import numpy as np, sys
import g01_flag as g
d=int(sys.argv[1]); nb=int(sys.argv[2]); G=g.flags(d,nb,nb)
lo,hi=-0.21,-0.3333
for it in range(int(sys.argv[3])):
    mid=(lo+hi)/2; st,lam=g.feas(d,mid,G)
    if st in ('optimal','optimal_inaccurate'): lo=mid
    else: hi=mid
    print("  T=%d alpha=%.5f %s"%(len(G),mid,st),flush=True)
print("RESULT d=%d T=%d flagged n=1 necessary threshold in [%.5f, %.5f]"%(d,len(G),hi,lo),flush=True)
