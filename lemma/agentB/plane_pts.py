import numpy as np,sys
sys.path.insert(0,'.')
from plane2 import minq
pts=[[0.55,0.45,0.45,0.45],[0.51,0.3,0.3,0.3],[0.51,0.1,0.1,0.1],[0.6,0.,0.,0.],[0.6,0.2,0.2,0.2],[0.6,0.3,0.3,0.],[0.6,0.4,0.,0.],
     [0.7,0.3,0.3,0.],[0.7,0.2,0.2,0.2],[0.7,0.25,0.25,0.25]]
for p in pts:
    print(p,[round(minq(p,s,restarts=10)/2,6) for s in [1,-1]],flush=True)
