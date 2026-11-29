import numpy as np,sys
sys.path.insert(0,'.')
from werner_params import mv,tmax
for s in [1,-1]:
  for tf in [[0.5,0.5],[0.3,0.3],[0.2,0.6],[0.,0.5],[0.4,0.4],[0.1,0.1]]:
    print(s,tf,round(tmax(tf,s),5),flush=True)
