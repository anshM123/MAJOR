import sys, os, time; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, torch, twb
for n in [3,4,5,6]:
    p = torch.tensor(np.random.default_rng(0).standard_normal(8*2**n), requires_grad=True)
    t0=time.time()
    for _ in range(3):
        U,V = twb.frame_t(p,n,2); v = twb.excess(U,V,n,2/3); v.backward()
    print(n, (time.time()-t0)/3)
