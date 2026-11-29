import numpy as np, itertools
from lib import *
rng = np.random.default_rng(1)
def rep(name, maps, starts=20):
    v, x, y = altmin(maps, rng, starts=starts)
    print(f"{name:40s} min = {v: .6e}", flush=True)
    return v
# sanity: MP n=2,3
rep("F", [F]); rep("TF", [TF]); rep("G", [G]); rep("TG",[TG])
rep("TF x F (expect 1/36=%.4e)"%(1/36), [TF, F])
rep("TF x F x F (expect %.4e)"%(1/216), [TF, F, F])
rep("G x G (expect -1/72=%.4e)"%(-1/72), [G, G])
# T2: G x T_S F^m
for m in [1,2,3]:
    for k in range(m+1):
        maps = [G] + [TF]*k + [F]*(m-k)
        rep(f"G x TF^{k} x F^{m-k}", maps)
        maps = [TG] + [TF]*k + [F]*(m-k)
        rep(f"TG x TF^{k} x F^{m-k}", maps)
# T3
rep("TF x W x W", [TF, W, W])
rep("TF x Q x Q + ... check TF x W", [TF, W])
rep("TF x TF x W", [TF, TF, W])
rep("TF x F x W", [TF, F, W])
