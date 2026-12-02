# consistency: torch evaluator vs brute-force numpy from definitions
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentAMAH2")
import numpy as np, torch
from core import *
rng=np.random.default_rng(1)
d=3; t=2/3; worst=0
for trial in range(30):
    K=rng.integers(1,4)
    r=lambda: rng.standard_normal((d,d))+1j*rng.standard_normal((d,d))
    u0=r(); v0=r(); Us=[r() for _ in range(K)]; Vs=[r() for _ in range(K)]
    T=lambda m: torch.tensor(m,dtype=CD)
    lhs,DU,DV,e0,E1=amah_parts(T(u0),T(v0),torch.stack([T(m) for m in Us]),torch.stack([T(m) for m in Vs]),t)
    rhs=amah_rhs(DU,DV,e0,E1,t)
    l2,r2=np_amah(u0.reshape(-1),v0.reshape(-1),[m.reshape(-1) for m in Us],[m.reshape(-1) for m in Vs],t)
    worst=max(worst,abs(lhs.item()-l2)/l2,abs(rhs.item()-r2)/r2)
print('max rel diff torch vs brute force',worst)
