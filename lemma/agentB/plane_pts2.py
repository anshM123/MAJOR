import numpy as np,sys
sys.path.insert(0,'.')
from plane2 import minq
for p in [[0.55,0.4,0.4,0.4],[0.6,0.3,0.3,0.3],[0.53,0.45,0.45,0.45],[0.52,0.47,0.47,0.47]]:
    print(p,round(minq(p,1,restarts=16)/2,7),flush=True)
