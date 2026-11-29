import numpy as np, sys
import fastblocks4 as F, rep4
from site4 import POSMAP, GT, NM, act
n=2
R = rep4.Relax4(n, verbose=False)
sys.path.insert(0, '/home/user/MAJOR/lemma/agentD')
from lib import rand_z
z = rand_z(n, np.random.default_rng(5)); z/=np.linalg.norm(z)
x = R.moments_from_z(z)
for b in POSMAP:
    for mode in ['full','id']:
        orig = F.rgroup
        if mode=='full':
            F.rgroup = lambda bb: [0]
        fb = F.build_blocks_fast(R, b, verbose=False)
        F.rgroup = orig
        slow = [bl for bl in R.blocks if bl[0]==b]
        print(b, mode, max(np.abs(R.gram(x,f)-R.gram(x,s)).max() for f,s in zip(fb,slow)))
