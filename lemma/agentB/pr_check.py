# Conjecture PR: (x)_s W_{t_s}, both signs, target-positive iff t_i+t_j<=1 (t in [0,1]^n)
import numpy as np,sys
sys.path.insert(0,'.')
from lib import *
from werner_params import terms
rng=np.random.default_rng(int(sys.argv[1]) if len(sys.argv)>1 else 0)
pts3=[[0.5,0.5,0.5],[0.7,0.3,0.3],[0.9,0.1,0.1],[1.0,0.,0.],[0.6,0.4,0.4],[0.8,0.2,0.2],[0.5,0.5,0.],[0.4,0.4,0.4],
      [0.75,0.25,0.1],[0.62,0.38,0.2]]
pts4=[[0.5]*4,[0.7,0.3,0.3,0.3],[0.9,0.1,0.1,0.1],[0.6,0.4,0.4,0.4],[0.5,0.5,0.5,0.]]
for pts,r in [(pts3,25),(pts4,6)]:
    for ts in pts:
        out=[]
        for s in [1,-1]:
            out.append(minimize(len(ts),terms(ts,s),restarts=r,iters=500,rng=rng)[0])
        print(ts,np.round(out,10),flush=True)
